""" Module for sky subtraction

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import numpy as np

from scipy.optimize import least_squares
from scipy import signal, interpolate, ndimage
from IPython import embed

from pypeit import log, utils
from pypeit import PypeItError


def pad_frame(_frame, detpad=300):
    """
    Clean the edges of the input frame and then pad the frame to avoid edge effects.

    Parameters
    ----------
    _frame : `numpy.ndarray`_
        Frame to be padded
    detpad : int
        Number of pixels to pad the frame on each side

    Returns
    -------
    _frame_pad : `numpy.ndarray`_
        Padded frame
    """
    _frame[0, :] = np.median(_frame[0:10, :], axis=0)
    _frame[-1, :] = np.median(_frame[-10:, :], axis=0)
    return np.pad(_frame, detpad, mode='edge')  # Model should be generated on padded data


def scattered_light_model_pad(param, img, detpad=300):
    """
    Construct a scattered light model for the input image, with the model parameters
    defined by param. This function is used to generate a model of the scattered light,
    based on a set of model parameters that have first been optimized using scattered_light().
    The model is generated on a padded version of the input image, and then trimmed to
    match the input image size.

    Parameters
    ----------
    param : `numpy.ndarray`_
        Model parameters that determine the scattered light based on the input img.
        Here is a list of the individual parameter meanings:

        * param[0] = Gaussian kernel width in the spatial direction
        * param[1] = Gaussian kernel width in the spectral direction
        * param[2] = Lorentzian kernel width in the spatial direction
        * param[3] = Lorentzian kernel width in the spectral direction
                        (directions are for a kernel angle of 0)
        * param[4] = Pixel shift of the scattered light in the spectral direction
        * param[5] = Pixel shift of the scattered light in the spatial direction
        * param[6] = Zoom factor of the scattered light in the spectral direction (~1)
        * param[7] = Zoom factor of the scattered light in the spatial direction (~1)
        * param[8] = constant offset for scattered light (independent of img)
        * param[9] = Kernel angle
        * param[10] = Relative importance of Gaussian vs Lorentzian.
                        0 < value < 1 means Lorentzian is weighted more
                        value > 1 means Gaussian is weighted more.
        * param[11] = Linear polynomial coefficient in the spatial direction
        * param[12] = Polynomial coefficient of the spatial-spectral cross term
        * param[13:] = Polynomial coefficients in the spectral direction, in
                        order of increasing degree
    img : `numpy.ndarray`_
        Image used to generate the scattered light model
    detpad : int
        Number of pixels to pad the frame on each side

    Returns
    -------
    model : `numpy.ndarray`_
        Model of the scattered light for the input
    """
    _frame_pad = pad_frame(img, detpad=detpad)
    return scattered_light_model(param, _frame_pad)[detpad:-detpad, detpad:-detpad]


def _build_scattered_light_kernel(param):
    """
    Construct the normalized 2D Gaussian+Lorentzian scattered-light kernel.

    Parameters
    ----------
    param : :class:`numpy.ndarray`
        Scattered-light model parameter vector.

    Returns
    -------
    kernel : :class:`numpy.ndarray`
        Normalized 2D smoothing kernel.
    """
    sigmx_g, sigmy_g, sigmx_l, sigmy_l = param[0], param[1], param[2], param[3]
    kern_angle, kern_scale = param[9], param[10]
    sigmx, sigmy = max(sigmx_g, sigmx_l), max(sigmy_g, sigmy_l)
    xk = np.arange(int(10 * sigmx)) - 5 * sigmx
    yk = np.arange(int(10 * sigmy)) - 5 * sigmy
    cos_a = np.cos(kern_angle)
    sin_a = np.sin(kern_angle)
    xkernrot = xk[None, :] * cos_a - yk[:, None] * sin_a
    ykernrot = xk[None, :] * sin_a + yk[:, None] * cos_a

    kernel_gaussian = np.exp(-((xkernrot / sigmx_g) ** 2 + (ykernrot / sigmy_g) ** 2))
    kernel_gaussian /= np.sum(kernel_gaussian)

    kernel_lorentzian = 1.0 / ((xkernrot / sigmx_l) ** 2 + (ykernrot / sigmy_l) ** 2 + 1.0)
    kernel_lorentzian /= np.sum(kernel_lorentzian)

    kernel = kernel_lorentzian + kern_scale * kernel_gaussian
    kernel /= np.sum(kernel)
    return kernel


def _eval_polyscale_1d(param, nspec, nspat):
    """
    Evaluate the separable 1D components of the scattered-light polynomial.

    The 2D polynomial scaling is ``poly_spec[y] + poly_spat[y] * spat_1d[x]``.

    Parameters
    ----------
    param : :class:`numpy.ndarray`
        Scattered-light model parameter vector.
    nspec : :obj:`int`
        Number of spectral pixels.
    nspat : :obj:`int`
        Number of spatial pixels.

    Returns
    -------
    poly_spec : :class:`numpy.ndarray`
        Spectral polynomial component of shape ``(nspec,)``.
    poly_spat : :class:`numpy.ndarray`
        Spectral coefficient of the linear spatial term of shape ``(nspec,)``.
    spat_1d : :class:`numpy.ndarray`
        Normalized spatial coordinates of shape ``(nspat,)``.
    """
    polyterms_spat = param[11:13]
    polyterms_spec = param[13:]
    spec_1d = np.arange(nspec) / (nspec - 1)
    spat_1d = np.arange(nspat) / (nspat - 1)
    poly_spec = (
        np.polyval(polyterms_spec[::-1], spec_1d)
        if polyterms_spec.size > 0 else np.zeros(nspec, dtype=float)
    )
    poly_spat = polyterms_spat[0] + polyterms_spat[1] * spec_1d
    return poly_spec, poly_spat, spat_1d


def _bilinear_clamped_separable(img, yq, xq):
    """
    Evaluate clamped bilinear interpolation on a unit-spaced separable grid.

    Matches :class:`scipy.interpolate.RectBivariateSpline` with ``kx=1, ky=1``
    evaluated on ``(yq, xq)`` over coordinates ``(arange(ny), arange(nx))``.

    Parameters
    ----------
    img : :class:`numpy.ndarray`
        2D image array of shape ``(ny, nx)``.
    yq : :class:`numpy.ndarray`
        1D query coordinates along axis 0.
    xq : :class:`numpy.ndarray`
        1D query coordinates along axis 1.

    Returns
    -------
    out : :class:`numpy.ndarray`
        Interpolated 2D array of shape ``(yq.size, xq.size)``.
    """
    ny, nx = img.shape
    if ny < 2 or nx < 2:
        spl = interpolate.RectBivariateSpline(
            np.arange(ny), np.arange(nx), img, kx=1, ky=1
        )
        return spl(yq, xq)
    yq_c = np.clip(yq, 0.0, ny - 1.0)
    xq_c = np.clip(xq, 0.0, nx - 1.0)
    iy = np.minimum(np.floor(yq_c).astype(np.intp), ny - 2)
    ix = np.minimum(np.floor(xq_c).astype(np.intp), nx - 2)
    fy = (yq_c - iy)[:, None]
    fx = (xq_c - ix)[None, :]
    tmp = img[iy, :] + fy * (img[iy + 1, :] - img[iy, :])
    return tmp[:, ix] + fx * (tmp[:, ix + 1] - tmp[:, ix])


def _eval_model_at_wpix(param, conv_img, wpix, spec_1d, spat_1d):
    """
    Evaluate the scattered-light model directly at ``wpix`` coordinates.

    Parameters
    ----------
    param : :class:`numpy.ndarray`
        Scattered-light model parameter vector.
    conv_img : :class:`numpy.ndarray`
        Convolved image of shape ``(nspec, nspat)``.
    wpix : :obj:`tuple`
        Two-tuple ``(y_idx, x_idx)`` of pixel coordinates to evaluate.
    spec_1d : :class:`numpy.ndarray`
        Normalized spectral coordinates of shape ``(nspec,)``.
    spat_1d : :class:`numpy.ndarray`
        Normalized spatial coordinates of shape ``(nspat,)``.

    Returns
    -------
    model_wpix : :class:`numpy.ndarray`
        1D model values at ``wpix``.
    """
    ny, nx = conv_img.shape
    shft_spec, shft_spat, zoom_spec, zoom_spat = param[4], param[5], param[6], param[7]
    constant = param[8]
    polyterms_spat = param[11:13]
    polyterms_spec = param[13:]
    poly_spec = (
        np.polyval(polyterms_spec[::-1], spec_1d)
        if polyterms_spec.size > 0 else np.zeros(ny, dtype=float)
    )
    poly_spat = polyterms_spat[0] + polyterms_spat[1] * spec_1d

    yq = np.clip(zoom_spec * (wpix[0] + shft_spec), 0.0, ny - 1.0)
    xq = np.clip(zoom_spat * (wpix[1] + shft_spat), 0.0, nx - 1.0)
    iy = np.minimum(np.floor(yq).astype(np.intp), ny - 2)
    ix = np.minimum(np.floor(xq).astype(np.intp), nx - 2)
    fy = yq - iy
    fx = xq - ix

    p0 = poly_spec[iy]
    p1 = poly_spec[iy + 1]
    s0 = poly_spat[iy]
    s1 = poly_spat[iy + 1]
    x0 = spat_1d[ix]
    x1 = spat_1d[ix + 1]

    z00 = (p0 + s0 * x0) * conv_img[iy, ix]
    z01 = (p0 + s0 * x1) * conv_img[iy, ix + 1]
    z10 = (p1 + s1 * x0) * conv_img[iy + 1, ix]
    z11 = (p1 + s1 * x1) * conv_img[iy + 1, ix + 1]

    v0 = z00 + fx * (z01 - z00)
    v1 = z10 + fx * (z11 - z10)
    return constant + v0 + fy * (v1 - v0)


class _ScattLightResidEvaluator:
    """
    Residual evaluator for :func:`scattered_light` with convolution caching.

    During finite-difference Jacobian evaluation in
    :func:`scipy.optimize.least_squares`, parameters that do not affect the 2D
    convolution kernel reuse the cached convolved image, avoiding redundant
    2D overlap-add convolutions.

    Parameters
    ----------
    wpix : :obj:`tuple`
        Two-tuple ``(y_idx, x_idx)`` of off-slit pixels included in the fit.
    img : :class:`numpy.ndarray`
        Padded data image of shape ``(nspec, nspat)``.
    """

    def __init__(self, wpix, img):
        self.wpix = wpix
        self.img = img
        self.img_wpix = img[wpix]
        ny, nx = img.shape
        self.spec_1d = np.arange(ny) / (ny - 1)
        self.spat_1d = np.arange(nx) / (nx - 1)
        self.last_kern_key = None
        self.last_conv = None

    @staticmethod
    def kernel_key(param):
        """
        Return a hashable key for the kernel-dependent parameters.

        Parameters
        ----------
        param : :class:`numpy.ndarray`
            Scattered-light model parameter vector.

        Returns
        -------
        key : :obj:`tuple`
            Tuple of the six kernel parameters.
        """
        return (
            float(param[0]), float(param[1]), float(param[2]), float(param[3]),
            float(param[9]), float(param[10])
        )

    def get_convolved(self, param):
        """
        Return the convolved image for ``param``, using the cache when valid.

        Parameters
        ----------
        param : :class:`numpy.ndarray`
            Scattered-light model parameter vector.

        Returns
        -------
        conv_img : :class:`numpy.ndarray`
            2D image convolved with the scattered-light kernel.
        """
        key = self.kernel_key(param)
        if key != self.last_kern_key:
            kernel = _build_scattered_light_kernel(param)
            self.last_conv = signal.oaconvolve(self.img, kernel, mode='same')
            self.last_kern_key = key
        return self.last_conv

    def __call__(self, param):
        """
        Compute the 1D residual vector at ``wpix`` for ``param``.

        Parameters
        ----------
        param : :class:`numpy.ndarray`
            Scattered-light model parameter vector.

        Returns
        -------
        resid : :class:`numpy.ndarray`
            1D residual vector ``img[wpix] - model[wpix]``.
        """
        conv_img = self.get_convolved(param)
        if conv_img.shape[0] < 2 or conv_img.shape[1] < 2:
            model = _scattered_light_model_from_conv(param, conv_img)
            return self.img_wpix - model[self.wpix]
        return self.img_wpix - _eval_model_at_wpix(
            param, conv_img, self.wpix, self.spec_1d, self.spat_1d
        )


def _scattered_light_model_from_conv(param, conv_img):
    """
    Build the full 2D scattered-light model from a pre-convolved image.

    Parameters
    ----------
    param : :class:`numpy.ndarray`
        Scattered-light model parameter vector.
    conv_img : :class:`numpy.ndarray`
        Convolved image of shape ``(nspec, nspat)``.

    Returns
    -------
    model : :class:`numpy.ndarray`
        2D scattered-light model of shape ``(nspec, nspat)``.
    """
    shft_spec, shft_spat, zoom_spec, zoom_spat = param[4], param[5], param[6], param[7]
    constant = param[8]
    nspec, nspat = conv_img.shape
    poly_spec, poly_spat, spat_1d = _eval_polyscale_1d(param, nspec, nspat)
    polyscale = poly_spec[:, None] + poly_spat[:, None] * spat_1d[None, :]
    scale_img = polyscale * conv_img
    yq = zoom_spec * (np.arange(nspec) + shft_spec)
    xq = zoom_spat * (np.arange(nspat) + shft_spat)
    return constant + _bilinear_clamped_separable(scale_img, yq, xq)


def scattered_light_model(param, img):
    """ Model used to calculate the scattered light.

    The current model to generate the scattered light is a shifted, scaled, and blurred version of the
    data recorded on the detector. We allow for a shift in the spatial and spectral direction, and the
    blurring kernel can have different widths in the spectral and spatial directions. Finally, the model
    includes a polynomial correction in the spectral direction to account for a change in the spectral
    efficiency of the scattered light relative to the detector image.

    Parameters
    ----------
    param : `numpy.ndarray`_
        Model parameters that determine the scattered light based on the input img.
        Here is a list of the individual parameter meanings:

        * param[0] = Gaussian kernel width in the spatial direction
        * param[1] = Gaussian kernel width in the spectral direction
        * param[2] = Lorentzian kernel width in the spatial direction
        * param[3] = Lorentzian kernel width in the spectral direction
                        (directions are for a kernel angle of 0)
        * param[4] = Pixel shift of the scattered light in the spectral direction
        * param[5] = Pixel shift of the scattered light in the spatial direction
        * param[6] = Zoom factor of the scattered light in the spectral direction (~1)
        * param[7] = Zoom factor of the scattered light in the spatial direction (~1)
        * param[8] = constant offset for scattered light (independent of img)
        * param[9] = Kernel angle
        * param[10] = Relative importance of Gaussian vs Lorentzian.
                        0 < value < 1 means Lorentzian is weighted more
                        value > 1 means Gaussian is weighted more.
        * param[11] = Linear polynomial coefficient in the spatial direction
        * param[12] = Polynomial coefficient of the spatial-spectral cross term
        * param[13:] = Polynomial coefficients in the spectral direction, in
                        order of increasing degree
    img : `numpy.ndarray`_
        Raw image that you want to compute the scattered light model.
        shape is (nspec, nspat)
        Model used to calculate the scattered light. This function is used to
        generate a model of the scattered light, based on a set of model parameters
        that have been optimized using self.scattered_light().

    Returns
    -------
    model : `numpy.ndarray`_
        Model of the scattered light for the input
    """
    kernel = _build_scattered_light_kernel(param)
    conv_img = signal.oaconvolve(img, kernel, mode='same')
    return _scattered_light_model_from_conv(param, conv_img)


def scattlight_resid(param, wpix, img):
    """ Residual function used to optimize the model parameters

    Parameters
    ----------
    param : `numpy.ndarray`_
        1D array of model parameters to use for the fitting function.
    wpix : tuple
        A tuple containing the x,y coordinates of the pixels in img
        to be used for computing the residual.
    img : `numpy.ndarray`_
        Data image to be used to compute the residual. Shape is (nspec, nspat)

    Returns
    -------
    resid : `numpy.ndarray`_
        A 1D vector of the residuals
    """
    if img.shape[0] < 2 or img.shape[1] < 2:
        model = scattered_light_model(param, img)
        return img[wpix] - model[wpix]
    kernel = _build_scattered_light_kernel(param)
    conv_img = signal.oaconvolve(img, kernel, mode='same')
    ny, nx = img.shape
    spec_1d = np.arange(ny) / (ny - 1)
    spat_1d = np.arange(nx) / (nx - 1)
    return img[wpix] - _eval_model_at_wpix(param, conv_img, wpix, spec_1d, spat_1d)


def scattered_light(frame, bpm, offslitmask, x0, bounds, detpad=300, debug=False):
    """ Calculate a model of the scattered light of the input frame.

    Parameters
    ----------
    frame : `numpy.ndarray`_
        Raw 2D data frame (nspec, nspat) to be used to compute the scattered light.
    bpm : `numpy.ndarray`_
        2D boolean array indicating the bad pixels (True=bad), same shape as frame
    offslitmask : `numpy.ndarray`_
        A boolean mask indicating the pixels that are on/off the slit (True = off the slit), same shape as frame
    x0 : `numpy.ndarray`_
        A 1D array containing the best-fitting model parameters
    bounds : :obj:`tuple`
        A tuple of two elements, containing two `numpy.ndarray`_ of the same length as x0. These
        two arrays contain the lower (first element of the tuple) and upper (second element of the tuple)
        bounds to consider on the scattered light model parameters.
    debug : :obj:`bool`, optional
        If True, debug the final model fit that's been output

    Returns
    -------
    scatt_img : `numpy.ndarray`_
        A 2D image of the scattered light determined from the input frame.
        Alternatively, if a constant value is used, a constant floating point
        value can be returned as well.
    modelpar : `numpy.ndarray`_
        A 1D array containing the best-fitting model parameters
    success : :obj:`bool`
        True if the fit was successful, False otherwise
    """
    # Convert the BPM to a GPM for convenience
    gpm = np.logical_not(bpm)

    # Replace bad pixels with the nearest good pixel
    _frame = utils.replace_bad(frame, bpm)

    # Pad the edges of the data
    _frame_pad = pad_frame(_frame, detpad)
    offslitmask_pad = np.pad(offslitmask * gpm, detpad, mode='constant', constant_values=0)  # but don't include padded data in the fit
    # Grab the pixels to be included in the fit
    wpix = np.where(offslitmask_pad)

    # Compute the best-fitting model parameters
    log.info("Performing a least-squares fit to the scattered light")
    resid_eval = _ScattLightResidEvaluator(wpix, _frame_pad)
    res_lsq = least_squares(resid_eval, x0, bounds=bounds, verbose=2, ftol=1.0E-4)

    # Store if this is a successful fit
    success = res_lsq.success
    if success:
        log.info("Generating best-fitting scattered light model")
        conv_best = resid_eval.get_convolved(res_lsq.x)
        scatt_img = _scattered_light_model_from_conv(
            res_lsq.x, conv_best
        )[detpad:-detpad, detpad:-detpad]
    else:
        log.warning("Scattered light model fitting failed")
        scatt_img = np.zeros_like(frame)

    if debug:
        # Do some checks on the results
        scatt_img_alt = scattered_light_model(x0, _frame_pad)[detpad:-detpad, detpad:-detpad]
        from matplotlib import pyplot as plt
        vmin, vmax = 0, np.max(scatt_img)#40
        plt.imshow(frame - scatt_img, vmin=-vmax/2, vmax=vmax/2)
        plt.show()
        print(res_lsq.x)

        plt.subplot(221)
        plt.imshow(_frame, vmin=vmin, vmax=vmax)
        plt.subplot(222)
        plt.imshow(scatt_img, vmin=vmin, vmax=vmax)
        plt.subplot(223)
        plt.imshow(frame - scatt_img, vmin=-vmax/2, vmax=vmax/2)
        plt.subplot(224)
        plt.imshow(_frame, vmin=-vmax/2, vmax=vmax/2)
        # plt.subplot(235)
        # plt.imshow(scatt_img_alt, vmin=vmin, vmax=vmax)
        # plt.subplot(236)
        # plt.imshow(_frame - scatt_img_alt, vmin=vmin, vmax=vmax)
        plt.show()
    return scatt_img, res_lsq.x, success


def mask_slit_regions(offslitmask, centrace, mask_regions=None):
    """ Exclude some user-specified inter-slit regions for the fine correction to the scattered light determination

    Parameters
    ----------
    offslitmask : `numpy.ndarray`_
        A boolean mask indicating the pixels that are on/off the slit (True = off the slit)
    centrace : `numpy.ndarray`_
        A 2D array, shape is (nspec, nslit), containing the central trace of each slit.
    mask_regions : :obj:`int`, :obj:`list`, optional
        A list of regions that should be excluded in the fine correction to the scattered light. A zero
        value indicates that all pixels left of the first slit will be masked. A value of one indicates
        that all pixels between the first and second slit will be masked, and so forth. A list of these
        integers can be supplied. If None, no inter-slit regions will be excluded. If an integer is
        specified, just one region will be excluded.

    Returns
    -------
    good_mask : `numpy.ndarray`_
        A 2D boolean array indicating the pixels that are suitable to use for the fine scattered light correction.
    """
    # Check if there are regions to be masked
    if mask_regions is None:
        log.warning("There are no inter-slit regions specified that need to be masked")
        return offslitmask
    elif isinstance(mask_regions, int):
        # Convert this to a list
        _mask_regions = [mask_regions]
    else:
        _mask_regions = mask_regions

    # Grab the dimensions
    nspec, nspat = offslitmask.shape
    nslit = centrace.shape[1]

    # Setup the pixel coordinates
    spat = np.arange(nspat)

    # Loop through all user-specified inter-slit regions to mask
    bad_mask = np.zeros_like(offslitmask)
    for ii in _mask_regions:
        if ii == 0:  # All pixels to the left of the first slit
            mask_pix = spat[None, :] < centrace[:, ii, None]
        elif ii == nslit:  # All pixels to the right of the last slit
            mask_pix = spat[None, :] > centrace[:, ii-1, None]
        else:  # Everything else in between
            mask_pix = (spat[None, :] > centrace[:, ii-1, None]) \
                   & (spat[None, :] < centrace[:, ii, None])
        # Exclude these pixels
        bad_mask[mask_pix] = True
    # Return the mask of good inter-slit pixels
    return offslitmask & np.logical_not(bad_mask)


def fine_correction(frame, bpm, offslitmask, method='median', polyord=2, debug=False):
    """ Calculate a fine correction to the residual scattered light of the input frame.

    Parameters
    ----------
    frame : `numpy.ndarray`_
        Raw 2D data frame (nspec, nspat) to be used to compute the fine correction of the scattered light.
        This frame should be the raw frame, minus the first estimate of the scattered light
        that has been derived from the :func:`scattered_light_model` function.
    bpm : `numpy.ndarray`_
        2D boolean array indicating the bad pixels (True=bad), same shape as frame
    offslitmask : `numpy.ndarray`_
        A boolean mask indicating the pixels that are on/off the slit (True = off the slit), same shape as frame
    method : :obj:`str`, optional
        Method to use to determine the fine correction to the scattered light. Options are:
            - 'median': Use the median of the off-slit pixels to determine the scattered light
            - 'poly': Use a polynomial fit to the off-slit pixels to determine the scattered light. If this
                        option is chosen, the polynomial order must be specified. See `polyord` below.
    polyord : :obj:`int`, optional
        Polynomial order to use for fitting the residual scattered light in the spatial direction.
    debug : :obj:`bool`, optional
        If True, debug the final model fit that's been output

    Returns
    -------
    scatt_img : `numpy.ndarray`_
        A 2D image (nspec, nspat) of the fine correction to the scattered light determined from the input frame.
    """
    if method not in ['median', 'poly']:
        raise PypeItError("Unrecognized method to determine the fine correction to the scattered light: {:s}".format(method))
    log.info("Performing a fine correction to the scattered light using the {:s} method".format(method))
    nspec, nspat = frame.shape
    if method == 'median':
        # Use the median of the off-slit pixels to determine the scattered light
        mask = bpm | np.logical_not(offslitmask)
        frame_msk = np.ma.array(frame, mask=mask)
        scatt_light_fine = np.repeat(np.ma.median(frame_msk, axis=1).data[:, np.newaxis], nspat, axis=1)
    elif method == 'poly':
        # Convert the BPM to a GPM for convenience
        gpm = np.logical_not(bpm)

        # Define some useful variables
        xspat = np.linspace(0, 1, nspat)
        fit_mask = offslitmask & gpm
        ncoeff = polyord + 1
        # Set up the normal equations for a polynomial fit to each row.  Element (i,j)
        # of the matrix is the sum of x**(2*polyord - i - j) over the fitted pixels,
        # so it only depends on i+j and all the elements can be pulled from the same
        # set of moments.
        vand = np.vander(xspat, N=ncoeff)
        pows = np.vander(xspat, N=2 * polyord + 1)
        mask_f = fit_mask.astype(float)
        moments = mask_f @ pows
        hankel_idx = np.arange(ncoeff)[:, None] + np.arange(ncoeff)[None, :]
        lhs = moments[:, hankel_idx]
        rhs = (frame * mask_f) @ vand

        # Solve all well-conditioned rows in one batch, falling back to
        # np.polyfit for any under-determined or ill-conditioned rows
        # The last moment is the sum of x**0, i.e., the number of fitted pixels
        counts = moments[:, -1]
        good_rows = counts >= ncoeff
        cond_ok = np.zeros(nspec, dtype=bool)
        if np.any(good_rows):
            cond_ok[good_rows] = np.linalg.cond(lhs[good_rows]) < 1.0e12

        model = np.zeros_like(frame, dtype=float)
        if np.any(cond_ok):
            try:
                coeff_ok = np.linalg.solve(lhs[cond_ok], rhs[cond_ok, :, None])[:, :, 0]
                model[cond_ok, :] = coeff_ok @ vand.T
            except np.linalg.LinAlgError:
                cond_ok[:] = False

        fallback_rows = np.flatnonzero(np.logical_not(cond_ok))
        for yy in fallback_rows:
            gd = np.where(fit_mask[yy, :])
            coeff = np.polyfit(xspat[gd], frame[yy, :][gd], polyord)
            model[yy, :] = np.polyval(coeff, xspat)
        # Median filter in the spectral direction to smooth out irregularities in the fine correction
        model_med = ndimage.median_filter(model, size=(50, 1))  # Median filter to get rid of CRs
        scatt_light_fine = ndimage.gaussian_filter(model_med, sigma=10)  # Gaussian filter to smooth median filter
    if debug:
        from matplotlib import pyplot as plt
        vmin, vmax = -np.max(scatt_light_fine), np.max(scatt_light_fine)
        plt.subplot(121)
        plt.imshow(frame, vmin=vmin, vmax=vmax)
        plt.subplot(122)
        plt.imshow(frame-scatt_light_fine, vmin=vmin, vmax=vmax)
        plt.show()
    # Return the fine correction model of the scattered light
    return scatt_light_fine
