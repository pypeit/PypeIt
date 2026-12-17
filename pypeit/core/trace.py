"""
Module with generalized tracing routines.

Routines are primarily used for tracing slit edges.

TODO: Add object and wavelength tracing routines here?

TODO: Is there a way that we could define this link so that it's
accessible by the docstring of all modules?

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from collections import Counter

from IPython import embed

import numpy as np
from scipy import ndimage, signal, optimize, special
from matplotlib import pyplot as plt

from astropy.stats import sigma_clipped_stats, sigma_clip

from pypeit import log
from pypeit import PypeItError
from pypeit import utils
from pypeit.core import arc
from pypeit.core import fitting
from pypeit.core import moment
from pypeit.core import sampling

# TODO: Some of these functions could probably just live in pypeit.edges

def detect_slit_edges(flux, bpm=None, median_iterations=0, min_sqm=30., sobel_mode='nearest',
                      sobel_enhance=0, sigdetect=30., grow_bpm=5):
    r"""
    Find slit edges using the input image.

    The primary algorithm is to run a Sobel filter on the image and
    then trigger on all significant gradients. Positive gradients are
    left edges, negative gradients are right edges.

    Args:
        flux (`numpy.ndarray`_):
            Calibration frame used to identify slit edges. Likely a
            flat-field image that has been lightly smoothed in the
            spectral direction. The image should also have its bad
            pixels replaced (see
            :func:`pypeit.core.procimg.replace_columns`). The image
            *must* follow the pypeit convention, with shape
            :math:`(N_{\rm spec}, N_{\rm spat})`.
        bpm (`numpy.ndarray`_, optional):
            A boolean or integer bad-pixel mask.  If None, all pixels
            are assumed valid.  This is used to ignore features in the
            image that may be due to bad pixels.
        median_iterations (:obj:`int`, optional):
            Number of median smoothing iteration to perform on the trace
            image.  The size of the smoothing is always (7,3).  For
            long-slit data, we recommend `median_iterations=0`.
        min_sqm (:obj:`float`, optional):
            Minimum error used when detecting a slit edge.  TODO: This
            needs a better description.
        sobel_mode (:obj:`str`, optional):
            Mode to use with the Sobel filter.  See
            `scipy.ndimage.sobel`_.
        sobel_enhance (:obj:`int`, optional):
            If slit edges are not well-defined (e.g. blurred) set this
            parameter to a number greater than zero to enhance the edge detection.
        sigdetect (:obj:`float`, optional):
            Threshold for edge detection.
        grow_bpm (int, optional):
            The sobel_sig and edg_img are masked using the bpm. This is done by convolving the bpm with
            a spatial boxcar of width grow_bpm pixels, ensuring that pixels which touched bad pixels are also masked.

    Returns:
        tuple: Returns two `numpy.ndarray`_ objects -- (1) The image of the
            significance of the edge detection in sigma and (2) the array
            isolating the slit edges. In the latter, left edges have a
            value of -1 and right edges have a value of 1.
    """
    # Checks
    if flux.ndim != 2:
        raise PypeItError('Trace image must be 2D.')
    if bpm is not None and bpm.shape != flux.shape:
        raise PypeItError('Mismatch in mask and trace image shapes.')

    # Specify how many times to repeat the median filter.  Even better
    # would be to fit the filt/sqrt(abs(binarr)) array with a Gaussian
    # near the maximum in each column
    log.info("Detecting slit edges in the trace image")

    # Generate sqrt image
    sqmstrace = np.sqrt(np.abs(flux))

    # Median filter
    # TODO: Add size to parameter list
    for ii in range(median_iterations):
        sqmstrace = ndimage.median_filter(sqmstrace, size=(7, 3))

    # Replace pixel values near 0
    sqmstrace[(sqmstrace < 1.0) & (sqmstrace >= 0.0)] = 1.0
    sqmstrace[(sqmstrace > -1.0) & (sqmstrace <= 0.0)] = -1.0

    # Filter with a Sobel
    filt = ndimage.sobel(sqmstrace, axis=1, mode=sobel_mode)
    # Enhance blurred edges
    if sobel_enhance > 0:
        filt = sobel_enhance * ndimage.uniform_filter1d(filt, size=sobel_enhance, axis=1)
    # Apply the bad-pixel mask
    if bpm is not None:
        # NOTE: Casts to float because filt is float
        filt *= (1.0 - bpm)
    # Significance of the edge detection
    sobel_sig = np.sign(filt)*np.power(filt,2)/np.maximum(sqmstrace, min_sqm)

    # First edges assigned according to S/N
    # TODO: why not match the sign of the Sobel image to the edge it
    # traces? I.e., why is the sign flipped?
    # Answer: I defined left as -1 (i.e. counting from left to right (-1, 0, +1) = (left, middle, right)
    tedges = np.zeros(flux.shape, dtype=float)
    tedges[np.where(sobel_sig > sigdetect)] = -1.0  # A positive gradient is a left edge
    tedges[np.where(sobel_sig < -sigdetect)] = 1.0  # A negative gradient is a right edge

    
    # Clean the edges
    wcl = np.where((ndimage.maximum_filter1d(sobel_sig, 10, axis=1) == sobel_sig) & (tedges == -1))
    wcr = np.where((ndimage.minimum_filter1d(sobel_sig, 10, axis=1) == sobel_sig) & (tedges == 1))
    edge_img = np.zeros(sobel_sig.shape, dtype=int)
    edge_img[wcl] = -1
    edge_img[wcr] = 1

    if bpm is not None:
        log.info("Applying bad pixel mask")
        # JFH grow the bad pixel mask in the spatial direction
        _nave = np.fmin(grow_bpm, flux.shape[0])
        # Construct the kernel for mean calculation
        kernel = np.ones((1, _nave)) / float(_nave)
        bpm_grow = ndimage.convolve(bpm.astype(float), kernel, mode='nearest') > 0.0
        edge_img *= (1 - bpm_grow)
        sobel_sig *= (1 - bpm_grow)

    return sobel_sig, edge_img


def identify_traces(edge_img, max_spatial_separation=4, follow_span=10, minimum_spec_length=50):
    r"""
    Follow slit edges to identify unique slit traces.

    Args:
        edge_img (`numpy.ndarray`_):
            An array marked with -1 for left slit edges and +1 for
            right slit edges and 0 everywhere else. The image *must*
            follow the pypeit convention, with shape :math:`(N_{\rm
            spec},N_{\rm spat})`. See :func:`detect_slit_edges`.
        max_spatial_separation (:obj:`int`, optional):
            The maximum spatial separation between two edges in proximal
            spectral rows before they become separated into different
            slit traces.
        follow_span (:obj:`int`, optional):
            The number of previous spectral rows to consider when
            following slits forward.
        minimum_spec_length (:obj:`int`, optional):
            The minimum number of spectral rows in an edge trace.
            Traces that do not meet this criterion are ignored.

    Returns:
        `numpy.ndarray`_: An integer array with trace ID numbers at
        pixels locating the edge of that trace. Negative traces are
        for left edges, positive for right edges. The number of left
        and right traces can be determined using
        :func:`count_edge_traces`. Pixels not associated to any edge
        have a value of 0.
    """
    log.info('Finding unique traces among detected edges.')
    # Check the input
    if edge_img.ndim > 2:
        raise PypeItError('Provided edge image must be 2D.')
    if not np.all(np.isin(np.unique(edge_img), [-1,0,1])):
        raise PypeItError('Edge image must only have -1, 0, or 1 values.')

    # No edges were detected.
    if np.all(edge_img == 0):
        log.warning('No edges were found!')
        return np.zeros_like(edge_img, dtype=int)

    # Find the left and right coordinates
    lx, ly = np.where(edge_img == -1)
    rx, ry = np.where(edge_img == 1)
    x = np.concatenate((lx, rx))
    # Put left traces at negative y
    y = np.concatenate((-ly, ry))

    # The trace ID to associate with each coordinate
    traceid = np.full_like(x, -1)

    # Loop over spectral channels
    last = 0
    for row in range(np.amin(x), np.amax(x)+1):
        # Find the slit edges in this row
        indx = x == row
        in_row = np.sum(indx)
        if in_row == 0:
            # No slits found in this row
            continue

        # Find the unique edge y positions in the selected set of
        # previous rows and their trace IDs
        prev_indx = np.logical_and(x < row, x > row - follow_span)
        if not np.any(prev_indx):
            # This is likely the first row or the first row with any
            # slit edges
            traceid[indx] = np.arange(in_row)+last
            last += in_row
            continue
        uniq_y, uniq_i = np.unique(y[prev_indx], return_index=True)
        uniq_t = traceid[prev_indx][uniq_i]

        # Assign trace IDs to this row
        #   - First match to any previous IDs
        row_trace = np.full(in_row, -1)
        for i, _y in enumerate(y[indx]):
            dist = np.absolute(uniq_y-_y)
            mindist = np.argmin(dist)
            if dist[mindist] < max_spatial_separation:
                row_trace[i] = uniq_t[mindist]
        #   - Assign new trace IDs to unmatched edges
        unassigned = row_trace == -1
        n_unassigned = np.sum(unassigned)
        row_trace[unassigned] = np.arange(n_unassigned)+last
        last += n_unassigned
        #   - Assign all edges and continue
        traceid[indx] = row_trace

    # Reorder the traces and remove any that do not meet the specified
    # length.
    # TODO: This duplicates functionality in EdgeTraceSet. Rethink
    # this.
    #   - Left edges.  Given negative IDs starting with -1
    indx = y < 0
    left, reconstruct, counts = np.unique(traceid[indx], return_inverse=True, return_counts=True)
#    if np.any(counts > edge_img.shape[0]):
#        warnings.warn('Some traces have more pixels than allowed by the image.  The maximum '
#                      'spatial separation for the edges in a given trace may be too large.')
    good_trace = counts > minimum_spec_length
    left[:] = 0
    left[good_trace] = -1-np.arange(np.sum(good_trace))
    traceid[indx] = left[reconstruct]

    #   - Right edges.  Given positive IDs starting with 1
    indx = np.logical_not(indx)
    right, reconstruct, counts = np.unique(traceid[indx], return_inverse=True, return_counts=True)
#    if np.any(counts > edge_img.shape[0]):
#        warnings.warn('Some traces have more pixels than allowed by the image.  The maximum '
#                      'spatial separation for the edges in a given trace may be too large.')
    good_trace = counts > minimum_spec_length
    right[:] = 0
    right[good_trace] = 1+np.arange(np.sum(good_trace))
    traceid[indx] = right[reconstruct]

    # Construct the image with the trace IDs and return
    traceid_img = np.zeros_like(edge_img, dtype=int)
    traceid_img[x,np.absolute(y)] = traceid
    return traceid_img


def count_edge_traces(edge_img):
    """
    Count the number of left and right edges traced.

    Args:
        edge_img (`numpy.ndarray`_):
            Image with edge trace pixels numbered by their associated
            trace.  Pixels with positive numbers follow right slit edges
            and negative numbers follow left slit edges.
    
    Returns:
        int or tuple:
        Two integers with the number of left and right edges,
        respectively.  Or 0 if the minimum input value is 0
    """
    # Avoid returning -0
    nleft = np.amin(edge_img)
    return 0 if nleft == 0 else -nleft, np.amax(edge_img)


def atleast_one_edge(edge_img, bpm=None, flux_valid=True, buffer=0, copy=False):
    """
    Ensure that there is at least one left and one right slit edge
    identified.

    This is especially useful for long slits that fill the full
    detector, e.g. Shane Kast.

    Args:
        edge_img (`numpy.ndarray`_):
            Image with edge trace pixels numbered by their associated
            trace.  Pixels with positive numbers follow right slit edges
            and negative numbers follow left slit edges.
        bpm (`numpy.ndarray`_, optional):
            Integer (0 unmasked; 1 masked) or boolean array indicating
            bad pixels in the image.  If None, all pixels are considered
            good.
        flux_valid (:obj:`bool`, optional):
            The flux in the image used to construct the edge traces is
            valid meaning that any problems should not be an issue with
            the trace image itself.
        buffer (:obj:`int`, optional):
            If adding an edge, this is the minimum number of pixels
            near the detector edge at which to place the edge.
        copy (:obj:`bool`, optional):
            Copy `edge_img` to a new array before making any
            modifications.  Otherwise, `edge_img` is modified in-place.
   
    Returns:
        `numpy.ndarray`_: The modified trace image, which is either a
        new array or points to the in-place modification of `edge_img`
        according to the value of `copy`.  If no slit edges were found
        and the flux in the trace image is invalid (`flux_valid=False`),
        function returns `None`.
    """
    # Get the number of traces
    nleft, nright = count_edge_traces(edge_img)

    # Determine whether or not to edit the image in place
    _edge_img = edge_img.copy() if copy else edge_img

    if nleft != 0 and nright != 0:
        # Don't need to add anything
        return _edge_img

    if nleft == 0 and nright == 0 and not flux_valid:
        # No traces and fluxes are invalid.
        # TODO: This used to just be a warning, but I'm having it stop
        # the code if no traces are found and the flux is low.
        raise PypeItError('Unable to trace any edges!  Image flux is low; check trace image is correct.')

    # Use the mask to determine the first and last valid pixel column
    sum_bpm = np.zeros(edge_img.shape[1]) if bpm is None else np.sum(bpm, axis=0) 

    if nleft == 0:
        # Add a left edge trace at the first valid column
        log.warning('No left edge found. Adding one at the detector edge.')
        gdi0 = np.min(np.where(sum_bpm[buffer:] == 0)[0]) + buffer
        _edge_img[:,gdi0] = -1

    if nright == 0:
        # Add a right edge trace at the last valid column
        log.warning('No right edge found. Adding one at the detector edge.')
        gdi1 = np.max(np.where(sum_bpm[:-buffer] == 0)[0])
        _edge_img[:,gdi1] = 1

    return _edge_img


# TODO: This needs to be better tested
def handle_orphan_edges(edge_img, sobel_sig, bpm=None, flux_valid=True, buffer=0, copy=False):
    """
    In the case of single left/right traces and multiple matching
    traces, pick the most significant matching trace and remove the
    others.

    If *no* left and/or right edge is present, this will add one using
    :func:`atleast_one_edge`.

    Args:
        edge_img (`numpy.ndarray`_):
            Image with edge trace pixels numbered by their associated
            trace.  Pixels with positive numbers follow right slit edges
            and negative numbers follow left slit edges.
        sobel_sig (`numpy.ndarray`_):
            Image with the significance of the edge detection.  See
            :func:`detect_slit_edges`.
        bpm (`numpy.ndarray`_, optional):
            Integer (0 unmasked; 1 masked) or boolean array indicating
            bad pixels in the image.  If None, all pixels are considered
            good.
        flux_valid (:obj:`bool`, optional):
            The flux in the image used to construct the edge traces is
            valid meaning that any problems should not be an issue with
            the trace image itself.
        buffer (:obj:`int`, optional):
            If adding an edge, this is the minimum number of pixels
            near the detector edge at which to place the edge; see
            :func:`atleast_one_edge`.
        copy (:obj:`bool`, optional):
            Copy `edge_img` to a new array before making any
            modifications. Otherwise, `edge_img` is modified
            in-place.

    Returns:
        `numpy.ndarray`_: The modified trace image, which is either a
        new array or points to the in-place modification of
        `edge_img` according to the value of `copy`.
    """
    # Get the number of traces
    nleft, nright = count_edge_traces(edge_img)

#    if nleft == 0 or nright == 0:
#        # Deal with no left or right edges
#        # TODO: I think we should skip this and handle it in sync()
#        _edge_img = atleast_one_edge(edge_img, bpm=bpm, flux_valid=flux_valid, buffer=buffer,
#                                     copy=copy)
#        # Update the number of edges
#        nleft, nright = count_edge_traces(_edge_img)
#    else:
#        # Just do basic setup
#        _edge_img = edge_img.copy() if copy else edge_img

    _edge_img = edge_img.copy() if copy else edge_img
    
#    if nleft != 1 and nright != 1 or nleft == 1 and nright == 1:
    if nleft == 0 or nright == 0 or nleft != 1 and nright != 1 or nleft == 1 and nright == 1:
        # Nothing to do
        return _edge_img

    if nright > 1:
        # To get here, nleft must be 1.  This is mainly in here for
        # LRISb, which is a real pain..
        log.warning('Only one left edge, and multiple right edges.')
        log.info('Restricting right edge detection to the most significantly detected edge.')
        # Find the most significant right trace
        best_trace = np.argmin([-np.median(sobel_sig[_edge_img==t]) for t in range(nright)])+1
        # Remove the other right traces
        indx = _edge_img == best_trace
        _edge_img[(_edge_img > 0) & np.logical_not(indx)] = 0
        # Reset the number to a single right trace
        _edge_img[indx] = 1
        return _edge_img

    # To get here, nright must be 1.
    log.warning('Only one right edge, and multiple left edges.')
    log.info('Restricting left edge detection to the most significantly detected edge.')
    # Find the most significant left trace
    best_trace = np.argmax([np.median(sobel_sig[_edge_img == -t]) for t in range(nleft)])+1
    # Remove the other left traces
    indx = _edge_img == best_trace
    _edge_img[(_edge_img > 0) & np.logical_not(indx)] = 0
    # Reset the number to a single left trace
    _edge_img[indx] = 1

    return _edge_img


def most_common_trace_row(trace_bpm, valid_frac=1/3.):
    ## JFH DO not use row and column in the docs!!!! Change everywhere to spectral spatial. Traces always
    ## run spectral
    """
    Find the spectral position (row) that crosses the most traces.

    If provided the mask for a single trace, this just returns the
    median of the unmasked rows.

    Args:
        trace_bpm (`numpy.ndarray`_):
            Bad-pixel mask for the trace data (True is bad; False is
            good). Can be a 1D array for a single trace or a 2D array
            with shape (nspec, ntrace) for multiple traces.
        valid_frac (:obj:`float`, optional):
            The valid fraction of the detector from which to choose
            the row. For example, if 1/3, only choose the row from
            the central third of the rows.

    Returns:
        :obj:`int`: The row that crosses the most valid trace data.
    """
    if trace_bpm.ndim == 1 or trace_bpm.shape[1] == 1:
        # Only a single vector provided. Use the central valid pixel
        rows = np.where(np.logical_not(np.squeeze(trace_bpm)))[0]
        return rows[rows.size//2]

    s,e = ((0.5 + np.array([-1,1])*valid_frac/2)*trace_bpm.shape[0]).astype(int)
    gpm = np.logical_not(trace_bpm[s:e,:])
    n_good = np.sum(gpm, axis=0)
    if np.all(n_good == e-s):
        # Trace positions are all valid over this section of the
        # detector, so just so use the central row
        return trace_bpm.shape[0]//2

    # Return the row with the most unmasked trace positions
    return Counter(np.where(gpm)[0]).most_common(1)[0][0] + s


def prepare_sobel_for_trace(sobel_sig, bpm=None, boxcar=5, side='left'):
    """
    Prepare the Sobel filtered image for tracing.

    This method:
        - Flips and/or truncates the pixel values based on the edge
          side to be traced (see ``side``).
        - Smooths along rows (spatially)

    Args:           
        sobel_sig (`numpy.ndarray`_):
            Image with the significance of the edge detection; see
            :func:`detect_slit_edges`.
        bpm (`numpy.ndarray`_, optional):
            Boolean bad-pixel mask (bad pixels are True).  If None, all pixels
            are considered good.  Must have the same shape as ``sobel_sig``.
        boxcar (:obj:`int`, optional):
            Boxcar smooth the detection image along rows before recentering the
            edge centers; see :func:`~pypeit.utils.boxcar_smooth_rows`. If less
            than 1, no smoothing is performed.
        side (:obj:`str`, optional):
            The side that the image will be used to trace. In the Sobel image,
            positive values are for left traces, negative for right traces. If
            ``'left'``, the image is clipped at a minimum value of -0.1. If
            ``'right'``, the image sign is flipped and then clipped at a minimum
            of -0.1. If None, the image is not flipped or clipped, only
            smoothed.

    Returns:
        `numpy.ndarray`_: The smoothed image.
    """
    # NOTE: This performs the operations of what was previously
    # performed on the object passed to trace_crude_init, as well as
    # the smoothing done at the beginning of that function
    if side not in ['left', 'right', None]:
        raise ValueError('Side must be left, right, or None.')
    # Keep both sides if the side is undefined.
    # TODO: This 0.1 is drawn out of the ether and different from what is done in peak_trace
    img = sobel_sig if side is None else np.maximum((1 if side == 'left' else -1)*sobel_sig, 0.1)
    # Returned the smoothed image
    wgt = None if bpm is None else np.logical_not(bpm).astype(float)
    return utils.boxcar_smooth_rows(img, boxcar, wgt=wgt, replace='zero')


def follow_centroid(flux, start_row, start_cen, ivar=None, bpm=None, fwgt=None, width=6.0,
                    maxshift_start=0.5, maxshift_follow=0.15, maxerror=0.2, continuous=True,
                    bitmask=None):
    """
    Follow the centroid of features in an image along the first axis.

    In the normal pypeit usage, this follows the spatial position
    (column) of a feature in the image as a function of spectral
    position (row).

    Starting from a specified row and input centers along each
    column, attempt to follow a set of features to both lower and
    higher rows in the provided image.

    Importantly, this function does not treat each row independently
    (as would be the case for a direct call to
    :func:`masked_centroid` for centroid positions along all rows),
    but treats the calculation of the centroids sequentially where
    the result for each row is dependent on and starts from the
    result from the previous row. The only independent measurement is
    the one performed at the input `start_row`. This function is much
    slower than :func:`masked_centroid` because of this introduced
    dependency.

    .. note::
        - This is an adaptation of ``trace_crude`` from ``idlspec2d``.
        - You should consider smoothing the input ``flux`` array
          before passing it to this function. See
          :func:`pypeit.utils.boxcar_smooth_rows`. For example::

            smimg = utils.boxcar_smooth_rows(img, nave, wgt=inmask)
            cen, cene, cenm = trace.follow_centroid(smimg, ...)

    Args:
        flux (`numpy.ndarray`_):
            Image used to weight the column coordinates when
            recentering. For example, when tracing slit edges, this
            should typically be the Sobel-filtered trace image after
            adjusting for the correct side and performing any
            smoothing; see :func:`prepare_sobel_for_trace`. In any
            case, consider that this image may need to be smoothed
            for robust output from this function. See
            :func:`pypeit.utils.boxcar_smooth_rows`.
        start_row (:obj:`int`):
            Row at which to start the calculation. The function
            begins with this row and then continues first to higher
            indices and then to lower indices.
        start_cen (:obj:`int`, `numpy.ndarray`_, optional):
            One or more coordinates to recenter. If an array, must be
            1D.
        ivar (`numpy.ndarray`_, optional):
            Inverse variance in the image. If not provided, unity
            variance is assumed. Used for the calculation of the
            errors in the moment analysis. If this is not provided,
            be careful with the value set for `maxerror` (see below).
        bpm (`numpy.ndarray`_, optional):
            A boolean bad-pixel mask used to ignore pixels in the
            image (bad pixels are True).
        fwgt (`numpy.ndarray`_, optional):
            An additional weight to apply to each pixel in `flux`. If
            None, weights are uniform.
        width (:obj:`float`, `numpy.ndarray`_, optional):
            The size of the window about the provided starting center
            for the moment integration window. See
            :func:`pypeit.core.moment.moment1d`.
        maxshift_start (:obj:`float`, optional):
            Maximum shift in pixels allowed for the adjustment of the
            first row analyzed.
        maxshift_follow (:obj:`float`, optional):
            Maximum shift in pixels between centroids in adjacent
            rows as the routine follows the feature away from the
            first row analyzed.
        maxerror (:obj:`float`, optional):
             Maximum allowed error in the centroid returned by
            :func:`pypeit.core.moment.moment1d`.
        continuous (:obj:`bool`, optional):
            Keep only the continuous part of the feature trace from
            the starting row.
        bitmask (:class:`pypeit.core.bitmask.BitMask`, optional):
            Object used to flag the feature traces. If None,
            assessments use a boolean array to flag traces. If not
            None, errors will be raised if the object cannot
            interpret the correct flag names defined. This function
            uses the DISCONTINUOUS flag.

    Returns:
        tuple: Three numpy arrays are returned. the optimized center, an
            estimate of the error, and a bad-pixel mask (masked values
            are True).
    """
    if flux.ndim != 2:
        raise ValueError('Input image must be 2D.')
    # Shape of the image with pixel weights
    nr, nc = flux.shape

    # Instantiate theses supplementary arrays here to speed things up
    # in iterative calling of moment1d. moment1d will check the array
    # sizes. TODO: moment1d no longer instantiates these if they're not
    # provided, so this likely isn't necessary; testing required.
    _ivar = np.ones_like(flux, dtype=float) if ivar is None else ivar
    _bpm = np.zeros_like(flux, dtype=bool) if bpm is None else bpm
    _fwgt = np.ones_like(flux, dtype=float) if fwgt is None else fwgt

    # Number of starting coordinates
    _cen = np.atleast_1d(start_cen)
    nt = _cen.size
    # Check coordinates are within the image
    if np.any((_cen > nc-1) | (_cen < 0)) or start_row < 0 or start_row > nr-1:
        raise ValueError('Starting coordinates incompatible with input image!')
    # Check the dimensionality
    if _cen.ndim != 1:
        raise ValueError('Input coordinates to be at most 1D.')

    # Instantiate output; just repeat input for all image rows.
    xc = np.tile(_cen, (nr,1)).astype(float)
    xe = np.zeros_like(xc, dtype=float)
    xm = np.zeros_like(xc, dtype=bool) if bitmask is None \
                else np.zeros_like(xc, dtype=bitmask.minimum_dtype())

    # NOTE: This is effectively the old trace_crude_init

    # Recenter the starting row
    i = start_row
    xc[i,:], xe[i,:], xm[i,:] = masked_centroid(flux, xc[i,:], width, ivar=_ivar, bpm=_bpm,
                                                fwgt=_fwgt, row=i, maxshift=maxshift_start,
                                                maxerror=maxerror, bitmask=bitmask, fill='bound')

    # Go to higher indices using the result from the previous row
    for i in range(start_row+1,nr):
        xc[i,:], xe[i,:], xm[i,:] = masked_centroid(flux, xc[i-1,:], width, ivar=_ivar, bpm=_bpm,
                                                    fwgt=_fwgt, row=i, maxshift=maxshift_follow,
                                                    maxerror=maxerror, bitmask=bitmask,
                                                    fill='bound')

    # Go to lower indices using the result from the previous row
    for i in range(start_row-1,-1,-1):
        xc[i,:], xe[i,:], xm[i,:] = masked_centroid(flux, xc[i+1,:], width, ivar=_ivar, bpm=_bpm,
                                                    fwgt=_fwgt, row=i, maxshift=maxshift_follow,
                                                    maxerror=maxerror, bitmask=bitmask,
                                                    fill='bound')

    # NOTE: In edgearr_tcrude, skip_bad (roughly opposite of continuous
    # here) was True by default, meaning continuous would be False by
    # default.
    if not continuous:
        # Not removing discontinuous traces
        return xc, xe, xm

    # Keep only the continuous part of the trace starting from the
    # initial row
    # TODO: Instead keep the longest continuous segment?
    # TODO: Convert continuous from T/F to a tolerance that, e.g.,
    # allows for few-pixel discontinuities, but allows the trace to
    # pick back up again
    bad = xm > 0
    p = np.arange(nr)
    for i in range(nt):
        indx = bad[:,i] & (p > start_row)
        if np.any(indx):
            s = np.amin(p[indx])
            xm[s:,i] = True if bitmask is None else bitmask.turn_on(xm[s:,i], 'DISCONTINUOUS')
        indx = bad[:,i] & (p < start_row)
        if np.any(indx):
            e = np.amax(p[indx])-1
            xm[:e,i] = True if bitmask is None else bitmask.turn_on(xm[:e,i], 'DISCONTINUOUS')

    # Return centers, errors, and mask
    return xc, xe, xm


def masked_centroid(flux, cen, width, ivar=None, bpm=None, fwgt=None, row=None,
                    weighting='uniform', maxshift=None, maxerror=None, bitmask=None, fill='input',
                    fill_error=-1):
    """
    Measure the centroid within 1D apertures and flag and fill bad
    results.

    This is primarily a wrapper for
    :func:`pypeit.core.moment.moment1d` that flags the output.

    Data are flagged for the following reasons:
        - The centroids must always be within the aperture used by
          :func:`pypeit.core.moment.moment1d` (`OUTSIDEAPERTURE`).
        - The centroid cannot be within half an aperture of the image
          edge (`EDGEBUFFER`).
        - If `maxerror` is not None, the centroid error must be below
          the provided maximum (`MOMENTERROR`).
        - If `maxshift` is not None, the centroid must be different
          from the input value by less than the maximum
          (`LARGESHIFT`).

    The flags are provided as either a boolean array or an array of
    mask bits, depending on the value of `bitmask` (see below). The
    bitmask flags used for each criteria are given in the list above.
    If `fill` is 'input', the output centroids are replaced by the
    input value for any measurements captured by these flags. For
    centroids above `maxshift`, however, the replacement value can be
    at the maximum shift if `fill='bound'`.

    Args:
        flux (`numpy.ndarray`_):
            Array used for the centroid calculations.
        cen (`numpy.ndarray`_):
            Current estimate of the trace center.
        width (:obj:`float`):
            Passed directly to :func:`pypeit.core.moment.moment1d`;
            see the documentation there.
        ivar (`numpy.ndarray`_, optional):
            Inverse variance in `flux`; passed directly to
            :func:`pypeit.core.moment.moment1d`.
        bpm (`numpy.ndarray`_, optional):
            Boolean bad-pixel mask for `flux`; passed directly to
            :func:`pypeit.core.moment.moment1d`.
        fwgt (`numpy.ndarray`_, optional):
            A weight to apply to each pixel in `flux`; passed
            directly to :func:`pypeit.core.moment.moment1d`.
        row (:obj:`int`, optional):
            Row (index along the first axis; spectral position) in
            `flux` at which to recenter the trace position. See
            `row` in :func:`pypeit.core.moment.moment1d`.
        weighting (:obj:`str`, optional):
            Passed directly to :func:`pypeit.core.moment.moment1d`;
            see the documentation there.
        maxshift (:obj:`float`, optional):
            Maximum shift allowed between the input and recalculated
            centroid.  If None, no limit is applied.
        maxerror (:obj:`float`, optional):
            Maximum error allowed in the calculated centroid.
            Measurements with errors larger than this value are
            returned as the input center value. If None, no limit is
            applied.
        bitmask (:class:`pypeit.core.bitmask.BitMask`, optional):
            Object used to toggle the returned bit masks. If
            provided, must be able to interpret MATHERROR,
            OUTSIDEAPERTURE, EDGEBUFFER, MOMENTERROR, and LARGESHIFT
            flags. If None, the function returns boolean flags set to
            True if there was an error in
            :func:`pypeit.core.moment.moment1d` or if the error is
            larger than `maxerror` (and `maxerror` is not None);
            centroids that have been altered by the maximum shift are
            *not* flagged.
        fill (:obj:`str`, optional):
            A string keyword specifying how flagged centroids should
            be replaced. Options are:

                - 'input': Replace the flagged centroids with their
                  input value.
                - 'bound': *Only* for the case where the
                  centroid is outside the provided `maxshift`,
                  replace the centroid by the value at either the
                  positive or negative boundary edge. In all other
                  cases, the centroid is still replaced with the
                  input value. See replacement cases above.

        fill_error (:obj:`float`, optional):
            For flagged centroids, this error is replaced with this
            dummy value.

    Returns:
        tuple: Returns three `numpy.ndarray`_ objects. the new centers, the
            center errors, and the measurement flags with a data type
            depending on `bitmask`.
    """
    # Calculate the moments
    radius = width/2
    xfit, xerr, matherr = moment.moment1d(flux, cen, width, ivar=ivar, bpm=bpm, fwgt=fwgt,
                                          row=row, weighting=weighting, order=1,
                                          fill_error=fill_error)

    # Flag centroids outide the aperture and too close to the image edge
    outside_ap = (np.absolute(xfit - cen) > radius + 0.5)
    edge_buffer = (xfit < radius - 0.5) | (xfit > flux.shape[1] - 0.5 - radius)
    indx = matherr | outside_ap | edge_buffer
    xfit[indx] = cen[indx]
    xerr[indx] = fill_error
    if maxshift is None and maxerror is None and bitmask is None:
        # Nothing else to do
        ## TODO: JFH It seems like this shold be returning indx here and not matherr if bitmask is None.
        return xfit, xerr, indx

    # Flag large shifts
    if maxshift is not None:
        large_shift = np.absolute(xfit-cen) > maxshift
        if fill == 'bound':
            xfit = np.clip(xfit - cen, -maxshift, maxshift)+cen
        else:
            indx |= large_shift

    # Flag large errors
    if maxerror is not None:
        large_error = xerr > maxerror
        indx |= large_error

    # Replace flagged data with the input and dummy error
    xfit[indx] = cen[indx]
    xerr[indx] = fill_error

    # Toggle the mask bits
    if bitmask is not None:
        xmsk = np.zeros_like(xfit, dtype=bitmask.minimum_dtype())
        xmsk[matherr] = bitmask.turn_on(xmsk[matherr], 'MATHERROR')
        xmsk[outside_ap] = bitmask.turn_on(xmsk[outside_ap], 'OUTSIDEAPERTURE')
        xmsk[edge_buffer] = bitmask.turn_on(xmsk[edge_buffer], 'EDGEBUFFER')
        if maxerror is not None:
            xmsk[large_error] = bitmask.turn_on(xmsk[large_error], 'MOMENTERROR')
        if maxshift is not None:
            xmsk[large_shift] = bitmask.turn_on(xmsk[large_shift], 'LARGESHIFT')

    # Return the new centers, errors, and flags
    return xfit, xerr, indx if bitmask is None else xmsk

# NOTE: keck_run_july changes: maxdev changed from 5.0 to 2.0
def fit_trace(flux, trace_cen, order, ivar=None, bpm=None, trace_bpm=None, weighting='uniform',
              fwhm=3.0, maxshift=None, maxerror=None, function='legendre', maxdev=2.0, maxiter=25,
              niter=9, bitmask=None, debug=False, idx=None, xmin=None, xmax=None,
              flavor='trace'):
    """
    Iteratively fit the trace of a feature in the provided image.

    Each iteration performs two steps:

        - Remeasure the trace centroid using :func:`masked_centroid`.
          The size of the integration window (see the definition of
          the `width` parameter for
          :func:`pypeit.core.moment.moment1d`) depends on the type of
          weighting: For *uniform weighting*, the code does a third
          of the iterations with `width = 2*1.3*fwhm`, a third with
          `width = 2*1.1*fhwm`, and a third with `width = 2*fwhm`.
          For *Gaussian weighting*, all iterations use `width =
          fwhm/2.3548`.
        - Fit the centroid measurements with a 1D function of the
          provided order. See :func:`pypeit.core.fitting.PypeItFitCollection`.

    The number of iterations performed is set by the keyword argument
    `niter`. There is no convergence test, meaning that this number
    of iterations is *always* performed.

    Notes:
        Revision History:
            - 23-June-2018  Written by J. Hennawi

    Args:
        flux (`numpy.ndarray`_):
            Image to use for tracing. Must be 2D with shape (nspec,
            nspat).
        trace_cen (`numpy.ndarray`_):
            Initial guesses for trace centroids in the spatial
            dimension. This can either be an 2-d array with shape
            (nspec, nTrace) array, or a 1-d array with shape (nspec)
            for the case of a single trace.
        order (:obj:`int`):
            Order of function to fit to each trace.  See `function`.
        ivar (`numpy.ndarray`_, optional):
            Inverse variance of the image intensity.  If not provided,
            unity variance is used.  If provided, must have the same
            shape as `flux`.
        bpm (`numpy.ndarray`_, optional):
            Boolean array with the input bad-pixel mask for the image
            (pixels to ignore are True). If not provided, all values
            in `flux` are considered valid. If provided, must have
            the same shape as `flux`.
        trace_bpm (`numpy.ndarray`_, optional):
            Boolean array with the trace bad-pixel mask; i.e., places
            where you know the trace is going to be bad that you
            always want to mask in the fits. Shape must match
            `trace_cen`.
        weighting (:obj:`str`, optional):
            The weighting to apply to the position within each
            integration window (see options in
            :func:`pypeit.core.moment.moment1d`).
        fwhm (:obj:`float`, optional):
            The expected width of the feature to trace, which is used
            to define the size of the integration window during the
            centroid calculation; see description above.
        maxshift (:obj:`float`, optional):
            Maximum shift allowed between the input and recalculated
            centroid (see :func:`masked_centroid`). If None, no limit
            is applied.
        maxerror (:obj:`float`, optional):
            Maximum error allowed in the calculated centroid (see
            :func:`masked_centroid`). Measurements with errors larger
            than this value are returned as the input center value.
            If None, no limit is applied.
        function (:obj:`str`, optional):
            The name of the function to fit. Must be a valid
            selection. See :class:`pypeit.core.fitting.PypeItFitCollection`.
        maxdev (:obj:`float`, optional):
            If provided, reject points with `abs(data-model) >
            maxdev` during the fitting. If None, no points are
            rejected. See :func:`~pypeit.core.fitting.robust_fit`.
        maxiter (:obj:`int`, optional):
            Maximum number of rejection iterations allowed during the
            fitting. See :func:`~pypeit.core.fitting.robust_fit`.
        niter (:obj:`int`, optional):
            The number of iterations for this method; i.e., the
            number of times the two-step fitting algorithm described
            above is performed.
        bitmask (:class:`pypeit.core.bitmask.BitMask`, optional):
            Object used to toggle the returned bit masks in edge
            centroid measurements; see :func:`masked_centroid`.
        debug (:obj:`bool`, optional):
            Plot the data and the fits.
        idx (`numpy.ndarray`_, optional):
            Array of strings with the IDs for each object. Used only
            if `debug` is true for the plotting. Default is just a
            running number.
        xmin (:obj:`float`, optional):
            Lower reference for robust_fit polynomial fitting.
            Default is to use zero
        xmax (:obj:`float`, optional):
            Upper reference for robust_fit polynomial fitting.
            Default is to use the image size in nspec direction
        flavor (:obj:`str`, optional):
            Defines the type of fit performed. Only used by QA

    Returns:
        :obj:`tuple`: Returns four `numpy.ndarray`_ objects all with
        the same shape as the input positions (`trace_cen`) and
        provide:

            - The best-fitting positions of each trace determined by the
              polynomial fit.
            - The centroids of the trace determined by either flux- or
              Gaussian-weighting, to which the polynomial is fit.
            - The errors in the centroids.
            - Boolean flags for each centroid measurement (see
              :func:`~pypeit.core.moment.moment1d`).

    """
    # Ensure setup is correct
    if flux.ndim != 2:
        raise ValueError('Input image must be 2D.')
    if ivar is None:
        ivar = np.ones_like(flux, dtype=float)
    if ivar.shape != flux.shape:
        raise ValueError('Inverse variance array shape is incorrect.')
    if bpm is None:
        bpm = np.zeros_like(flux, dtype=bool)
    if bpm.shape != flux.shape:
        raise ValueError('Mask array shape is incorrect.')
    fwgt = np.ones_like(flux, dtype=float)
    if trace_bpm is None:
        trace_bpm = np.zeros_like(trace_cen, dtype=bool)
    if trace_bpm.shape != trace_cen.shape:
        raise ValueError('Trace mask array shape is incorrect.')

    # Allow for single vectors as input
    _trace_cen = trace_cen.reshape(-1,1) if trace_cen.ndim == 1 else trace_cen
    _trace_bpm = trace_bpm.reshape(-1, 1) if trace_cen.ndim == 1 else trace_bpm
    nspec, ntrace = _trace_cen.shape
    if _trace_cen.shape != _trace_bpm.shape:
        raise ValueError('Trace data and its bad-pixel mask do not have the same shape.')

    # Define the fitting limits
    if xmin is None:
        xmin = 0.0
    if xmax is None:
        xmax = float(nspec-1)

    # Setup the width to use for each iteration depending on the weighting used
    width = np.full(niter, 2*fwhm if weighting == 'uniform' else fwhm/2.3548, dtype=float)
    if weighting == 'uniform':
        width[:niter//3] *= 1.3
        width[niter//3:2*niter//3] *= 1.1

    # Abscissa for fitting; needs to be float type when passed to
    # TraceSet
    trace_coo = np.tile(np.arange(nspec), (ntrace,1)).astype(float)
    # Values to fit
    trace_fit = np.copy(_trace_cen)

    # Uniform weighting during the fit
    trace_fit_ivar = np.ones_like(trace_fit)
    # NOTE: keck_run_july changes: Added down-weighting of masked parts
    # of the trace.
    # TODO: This feels arbitrary
#    trace_fit_ivar[_trace_bpm] = 0.1**2
    trace_fit_ivar[_trace_bpm] = 0.01**2
    # JFH Changed this parameter from 0.1 to 0.01 to fix problem with NIRES slit extrapolation. In the future
    # we may need to make this parameter, but don't touch this number unless you know what you are doing.
    # JXP -- Squared to deal with proper usage of numpy legendre fitting routine

    for i in range(niter):
        # First recenter the trace using the previous trace fit/data.
        # See the replacement rules of masked_centroid for how
        # measurements that hit boundaries are treated. This replaces
        # any measurement that is outside the integration window,
        # within a buffer of the detector edge, above a maximum shift,
        # or is above the maximum error. In these cases, the output is
        # the same as the input and bad_trace has the relevant bit or
        # boolean.
        cen, err, msk = masked_centroid(flux, trace_fit, width[i], ivar=ivar, bpm=bpm, fwgt=fwgt,
                                        weighting=weighting, maxshift=maxshift, maxerror=maxerror,
                                        bitmask=bitmask)

        ################################################################
        # NOTE: keck_run_july changes: Now always replace the masked
        # data with the input trace data; downweight the masked points;
        # and include the masked points in the fit.

        # Always set the masked values to the initial input trace data.
        # The input trace data initially comes from either the standard
        # or the slit boundaries, and if we continually replace it for
        # all iterations we will naturally always extraplate the trace
        # to match the shape of a high S/N ratio fit (i.e. either the
        # standard or the flat which was used to determine the slit
        # edges.
        cen[_trace_bpm] = _trace_cen[_trace_bpm]

        # Do not do any kind of masking based on the trace recentering
        # errors. Trace fitting is much more robust when masked pixels
        # are simply replaced by the input trace values. Therefore,
        # masked pixels are not excluded from the fit, but we do give
        # them lower weight via that inverse variance. See the
        # instantation of trace_fit_ivar above.
        ################################################################


        # Fit the data
        fit_results = fitting.PypeItFitCollection(
            trace_coo, cen.T, ivar=trace_fit_ivar.T, func=function, order=order, xmin=xmin,
            xmax=xmax, maxdev=maxdev, maxiter=maxiter
        )

        # TODO: Keep this around for now. I wanted to see how each
        # iteration affected the centroids and fit.
#        if debug:
#            bad = msk.astype(bool)
#            good = np.logical_not(bad)
#            for i in range(trace_fit.shape[1]):
#                plt.scatter(trace_coo[i,:], trace_fit[:,i], color='0.7', marker='.', s=50, lw=0,
#                            label='input')
#                plt.scatter(trace_coo[i,good[:,i]], trace_cen[good[:,i],i],
#                            color='k', marker='.', s=50, lw=0, label='output')
#                plt.scatter(trace_coo[i,bad[:,i]], trace_cen[bad[:,i],i],
#                            color='C1', marker='x', s=20, lw=0.5, label='bad output')
#                plt.scatter(trace_coo[i,:], traceset.yfit[i,:], color='r', marker='.', s=50, lw=0,
#                            label='fit')
#            plt.show()

        # TODO: Report iteration number and mean/stddev in difference
        # of coefficients with respect to previous iteration

        # TODO: Do this (as was done before)? This means in the next
        # iteration, the values being fit are based on the results of
        # this fit even for the bad traces instead of the original
        # input data.
        trace_fit = fit_results.yfit.T

    # Plot the final fit if requested
    if debug:
        # Set the title based on the type of weighting used
        title_text = 'Flux Weighted' if weighting == 'uniform' else 'Gaussian Weighted'
        if idx is None:
            idx = np.arange(1,ntrace+1).astype(str)

        # Construct boolean flags
        inpgpm = np.logical_not(_trace_bpm)
        cengpm = np.logical_not(msk.astype(bool))
        fitgpm = fit_results.out_gpm.T
        bpm_fit = _trace_bpm & fitgpm
        bpm_rej = _trace_bpm & np.logical_not(fitgpm)
        gpm_bdcen_fit = inpgpm & np.logical_not(cengpm) & fitgpm
        gpm_bdcen_rej = inpgpm & np.logical_not(cengpm) & np.logical_not(fitgpm)
        gpm_gdcen_fit = inpgpm & cengpm & fitgpm
        gpm_gdcen_rej = inpgpm & cengpm & np.logical_not(fitgpm)

        for i in range(ntrace):
            # Plot data masked on input and included in fit using input
            # locations and lower weight
            if np.any(bpm_fit[:,i]):
                plt.scatter(trace_coo[i,bpm_fit[:,i]], cen[bpm_fit[:,i],i], marker='o',
                            color='cornflowerblue', s=30, label='Input masked, fit')

            # Plot data masked on input and included in fit using input
            # locations and lower weight, but rejected by the fit
            if np.any(bpm_rej[:,i]):
                plt.scatter(trace_coo[i,bpm_rej[:,i]], cen[bpm_rej[:,i],i], marker='x',
                            color='C6', s=30, label='Input masked, fit, rejected')

            # Plot data with bad recentroid measurements, included in
            # fit using input locations and lower weight
            if np.any(gpm_bdcen_fit[:,i]):
                plt.scatter(trace_coo[i,gpm_bdcen_fit[:,i]], cen[gpm_bdcen_fit[:,i],i], marker='o',
                            color='0.7', s=30, label='Centroid masked, fit')

            # Plot data with bad recentroid measurements, included in
            # fit using input locations and lower weight, but rejected
            # by the fit
            if np.any(gpm_bdcen_rej[:,i]):
                plt.scatter(trace_coo[i,gpm_bdcen_rej[:,i]], cen[gpm_bdcen_rej[:,i],i], marker='x',
                            color='C1', s=30, label='Centroid masked, fit, rejected')

            # Plot data with good recentroid measurements and included
            # in fit
            if np.any(gpm_gdcen_fit[:,i]):
                plt.scatter(trace_coo[i,gpm_gdcen_fit[:,i]], cen[gpm_gdcen_fit[:,i],i], marker='o',
                            color='k', s=30, label='Remeasured and fit')

            # Plot data with good recentroid measurements and included
            # in fit but rejected
            if np.any(gpm_gdcen_rej[:,i]):
                plt.scatter(trace_coo[i,gpm_gdcen_rej[:,i]], cen[gpm_gdcen_rej[:,i],i], marker='x',
                            color='C3', s=30, label='Remeasured, fit, and rejected')

            # Plot all input trace locations as a line
            plt.plot(trace_coo[i,:], _trace_cen[:,i], color='C2', linewidth=1.5,
                     linestyle='--', label='Input Trace Data')

            # Plot all input trace locations as a line
            plt.plot(trace_coo[i,:], trace_fit[:,i], color='r', linewidth=2.0,
                     linestyle='--', label='Fit')

            plt.title(title_text + ' Centroid fit for trace {0}.'.format(idx[i]))
            plt.ylim((0.995*np.amin(trace_fit[:,i]), 1.005*np.amax(trace_fit[:,i])))
            if flavor in ['tilts']:
                plt.xlabel('Spatial Pixel')
                plt.ylabel('Spectral Pixel')
            else:
                plt.xlabel('Spectral Pixel')
                plt.ylabel('Spatial Pixel')
            plt.legend()
            plt.show()

    # Returns the fit, the actual weighted traces and errors, and
    # measurement flags for the last iteration
    return trace_fit, cen, err, msk, fit_results


def build_trace_bpm(flux, trace_cen, bpm=None, boxcar=None, thresh=None, median_kernel=None):
    """
    Construct a bad-pixel mask for edge trace data.

    If no keyword arguments are provided, the traces are only masked
    when they land outside the bounds of the image.

    If both `boxcar` and `thresh` are provided, traces are also
    masked by extracting the provided image along the trace (see
    :func:`pypeit.core.moment.moment1d`) and flagging extracted
    values below the provided threshold.

    Args:
        flux (`numpy.ndarray`_):
            Image to use for tracing. Shape is expected to be (nspec,
            nspat).
        trace_cen (`numpy.ndarray`_):
            Trace locations. Can be a 1D array for a single trace or a
            2D array with shape (nspec, ntrace) for multiple traces.
        bpm (`numpy.ndarray`_, optional):
            Boolean array with the input bad-pixel mask for the
            image. If not provided, all values in `flux` are
            considered valid. If provided, must have the same shape
            as `flux`.
        boxcar (:obj:`float`, optional):
            The width of the extraction window used for all traces
            and spectral rows. If None, the trace mask will not
            consider the extracted flux.
        thresh (:obj:`float`, optional):
            The minimum valid value of the extraced flux used to mask
            the traces. If None, the trace mask will not consider the
            extracted flux.
        median_kernel (:obj:`int`, optional):
            The spectral width of the kernel to use with
            `scipy.signal.medfilt` to filter the *extracted* data
            before setting the trace mask based on the provided
            threshold. If None, the extracted data are not filtered
            before flagging data below the threshold.

    Returns:
        `numpy.ndarray`_: The boolean mask for the traces.
    """
    # Setup and ensure input is correct
    if flux.ndim != 2:
        raise ValueError('Input image must be 2D.')
    nspec, nspat = flux.shape
    if bpm is None:
        bpm = np.zeros_like(flux, dtype=bool)
    if bpm.shape != flux.shape:
        raise ValueError('Mask array shape is incorrect.')
    _trace_cen = trace_cen.reshape(-1,1) if trace_cen.ndim == 1 else trace_cen
    if _trace_cen.shape[0] != nspec:
        raise ValueError('Must provide trace position for each spectral pixel.')

    # Flag based on the trace positions
    trace_bpm = (_trace_cen < 0) | (_trace_cen > nspat - 1)

    if boxcar is None or thresh is None:
        # Only flagging based on the trace positions
        return trace_bpm

    # Get the extracted flux
    extract_flux = moment.moment1d(flux, _trace_cen, boxcar, bpm=bpm)[0]
    if median_kernel is not None:
        # Median filter the extracted data
        extract_flux = signal.medfilt(extract_flux, kernel_size=(median_kernel,1))
    return trace_bpm | (extract_flux < thresh)



# TODO: Add an option where the user specifies the number of slits, and
# so it takes only the highest peaks from detect_lines
def peak_trace(flux, ivar=None, bpm=None, trace_map=None, extract_width=None, smash_range=None,
               peak_thresh=100.0, peak_clip=None, trough=False, trace_median_frac=0.01,
               trace_thresh=10.0, fwhm_uniform=3.0, fwhm_gaussian=3.0, min_pkdist_frac_fwhm=5.0,
               maxshift=None, maxerror=None, function='legendre', order=5, maxdev=5.0, maxiter=25,
               niter_uniform=9, niter_gaussian=6, bitmask=None, show_fits=False, show_peaks=False):
    """
    Find and trace features in an image by identifying peaks/troughs
    after collapsing along the spectral axis.

    The image is either compressed directly or after rectification
    using the supplied ``trace_map``. The provided trace data *must*
    have the same shape as the input ``flux`` image and map each
    spatial position as a function of spectral position. This can be
    the output of :func:`~pypeit.core.pca.pca_predict` where the
    provided coordinates are ``np.arange(flux.shape[1])``; see also
    :func:`~pypeit.tracepca.TracePCA.predict`. The rectification of
    the input ``flux`` data is done using a boxcar extraction along
    the provided traces with a width of ``extract_width``; see
    :func:`~pypeit.core.moment.moment1d`.

    The (rectified) image is collapsed spectrally (see ``smash_range``)
    giving the sigma-clipped mean flux as a function of spatial
    position. Peaks are then isolated in this vector (see
    :func:`~pypeit.core.arc.detect_lines`).

    Traces that pass through these peak positions are then passed to
    two iterations of :func:`fit_trace`, which both remeasures the
    centroids of the trace and fits a polynomial to those trace data.
    The first iteration determines the centroids with uniform
    weighting, passing ``fwhm=fwhm_uniform`` to :func:`fit_trace`,
    and the second uses Gaussian weighting for the centroid
    measurements (passing ``fwhm=fwhm_gaussian`` to
    :func:`fit_trace`). The results of this second iteration of
    :func:`fit_trace` are the data returned.

    Troughs in the image can also be traced, which is done by
    flipping the sign of the image about its median and then
    repeating the "peak" finding and :func:`fit_trace` iterations. If
    troughs are fit, the traces are ordered with the set of peak
    traces first (the number of which is given by the last returned
    object of the function), followed by the trough traces.

    Args:
        flux (`numpy.ndarray`_):
            Image to use for tracing.
        ivar (`numpy.ndarray`_, optional):
            Inverse variance of the image intensity.  If not provided,
            unity variance is used.  If provided, must have the same
            shape as ``flux``.
        bpm (`numpy.ndarray`_, optional):
            Boolean array with the input bad-pixel mask for the
            image. If not provided, all values in ``flux`` are
            considered valid. If provided, must have the same shape
            as ``flux``.
        trace_map (`numpy.ndarray`_, optional):
            Trace data that maps the spatial position of all spectra
            as a function of spectral row. For example, this can be
            the output of :func:`~pypeit.core.pca.pca_predict` where
            the provided coordinates are
            ``np.arange(flux.shape[1])``; see also
            :func:`~pypeit.tracepca.TracePCA.predict`. This is used
            to rectify the input image so that spectra are
            identically organized along image rows (i.e., to select
            the ``i``th spectrum, one would slice with ``[:,i]``).
            Shape *must* be identical to ``flux``. If None, ``flux``
            is assumed to be rectified on input.
        extract_width (:obj:`float`, optional):
            The width of the extract aperture to use when rectifying
            the flux image. If None, set to ``fwhm_gaussian``.
        smash_range (:obj:`tuple`, optional):
            Spectral range over which to collapse the input image
            into the 1D flux as a function of spatial position. This
            1D vector is used to detect features for tracing. This is
            useful (and recommended) for defining the relevant
            detector range for data with spectra that do not span the
            length of the detector. The tuple gives the minimum and
            maximum in the fraction of the full spectral length
            (nspec). If None, the full image is collapsed.
        peak_thresh (:obj:`float`, optional):
            The threshold for detecting peaks in the image. See the
            ``input_thresh`` parameter for
            :func:`~pypeit.core.arc.detect_lines`.
        peak_clip (:obj:`float`, optional):
            Sigma-clipping threshold used to clip peaks with small
            values; no large values are clipped. If None, no clipping
            is performed. Generally, if the peak detection algorithm
            is finding insignificant peaks, one should instead raise
            the value of ``peak_thresh``.
        trough (:obj:`bool`, optional):
            Trace both peaks **and** troughs in the input image. This
            is done by flipping the value of the smashed image about
            its median value, such that troughs can be identified as
            peaks.
        trace_median_frac (:obj:`float`, optional):
            After rectification of the image and before refitting the
            traces, the rectified image is median filtered with a
            kernel width of ``trace_median_frac*nspec`` along the
            spectral dimension.
        trace_thresh (:obj:`float`, optional):
            After rectification and median filtering of the image
            (see ``trace_median_frac``), values in the resulting
            image that are *below* this threshold are masked in the
            refitting of the trace using :func:`fit_trace`.
        fwhm_uniform (:obj:`float`, optional):
            The ``fwhm`` parameter to use when using uniform
            weighting in the calls to :func:`fit_trace`. See
            description of the algorithm above.
        fwhm_gaussian (:obj:`float`, optional):
            The ``fwhm`` parameter to use when using Gaussian
            weighting in the calls to :func:`fit_trace`. See
            description of the algorithm above.
        min_pkdist_frac_fwhm (:obj:`float`, optional):
            Minimum allowed separation between same-side edge detections
            expressed relative to fwhm_gaussian.  See
            :func:`~pypeit.core.arc.detect_lines`.
        maxshift (:obj:`float`, optional):
            Maximum shift allowed between the input and recalculated
            centroid (see :func:`fit_trace`).
        maxerror (:obj:`float`, optional):
            Maximum error allowed in the calculated centroid (see
            :func:`fit_trace`).
        function (:obj:`str`, optional):
            The type of polynomial to fit to the trace data. See
            :func:`fit_trace`.
        order (:obj:`int`, optional):
            Order of the polynomial to fit to each trace. See
            :func:`fit_trace`.
        maxdev (:obj:`float`, optional):
            See :func:`fit_trace`. If provided, reject points with
            ``abs(data-model) > maxdev`` when fitting the trace. If
            None, no points are rejected.
        maxiter (:obj:`int`, optional):
            Maximum number of rejection iterations allowed during the
            fitting. See :func:`fit_trace`.
        niter_uniform (:obj:`int`, optional):
            The number of iterations for :func:`fit_trace` when edge
            measurements are based on uniform weighting. See
            description above.
        niter_gaussian (:obj:`int`, optional):
            The number of iterations for :func:`fit_trace` when edge
            measurements are based on Gaussian weighting. See
            description above.
        bitmask (:class:`~pypeit.core.bitmask.BitMask`, optional):
            Object used to toggle the returned bit masks in edge
            centroid measurements; see :func:`masked_centroid`.
        show_fits (:obj:`bool`, optional):
            Show (re)fits to edge traces.
        show_peaks (:obj:`bool`, optional):
            Show peaks detected in rectified and collapsed trace image.

    Returns:
        :obj:`tuple`: Returns four `numpy.ndarray`_ objects and the
        number of peak traces. The number of peak traces should be
        used to separate peak from trough traces; if ``trough`` is
        False, this will just be the total number of traces. The four
        `numpy.ndarray`_ objects provide:

            - The best-fitting positions of each trace determined by the
              polynomial fit.
            - The centroids of the trace determined by the
              Gaussian-weighting iteration, to which the polynomial is
              fit.
            - The errors in the Gaussian-weighted centroids.
            - Boolean flags for each centroid measurement (see
              :func:`~pypeit.core.moment.moment1d`).

    Raises:
        ValueError:
            Raised if the input ``flux`` is not two-dimensional or if
            the shape of ``ivar``, ``bpm``, or ``trace_map`` is not
            identical to ``flux``.
    """
    # Setup and ensure input is correct
    if flux.ndim != 2:
        raise ValueError('Input image must be 2D.')
    nspec, nspat = flux.shape
    if ivar is None:
        ivar = np.ones_like(flux, dtype=float)
    if ivar.shape != flux.shape:
        raise ValueError('Inverse variance array shape is incorrect.')
    if bpm is None:
        bpm = np.zeros_like(flux, dtype=bool)
    if bpm.shape != flux.shape:
        raise ValueError('Mask array shape is incorrect.')

    # Define the region to collapse
    if smash_range is None:
        smash_range = (0.,1.)

    # Set the image to collapse
    if trace_map is None:
        # Assume image already rectified
        flux_extract = flux
        # Just set the trace to the follow the spatial columns
        trace_map = np.tile(np.arange(nspat), (nspec,1))
    else:
        # Check there is a trace for each image pixel
        if trace_map.shape != flux.shape:
            raise ValueError('Provided trace data must match the image shape.')
        log.info('Rectifying image by extracting along trace for each spatial pixel')
        # TODO: JFH What should this aperture size be? I think fwhm=3.0
        # since that is the width of the sobel filter
        flux_extract = sampling.rectify_image(flux, trace_map, bpm=bpm, extract_width=fwhm_gaussian 
                                                if extract_width is None else extract_width)[0]

    # Collapse the image along the spectral direction to isolate peaks/troughs
    start, end = np.clip(np.asarray(smash_range)*nspec, 0, nspec).astype(int)
    log.info('Collapsing image spectrally between pixels {0}:{1}'.format(start, end))
    flux_smash_mean, flux_smash_median, flux_smash_sig \
            = sigma_clipped_stats(flux_extract[start:end,:], axis=0, sigma=4.0)

    # Offset by the median
    # TODO: If tracing Sobel-filtered image, this should be close to,
    # or identically, 0
    flux_median = np.median(flux_smash_mean)
    flux_smash_mean -= flux_median

    # Trace peak or both peaks and troughs
    label = ['peak', 'trough'] if trough else ['peak']
    sign = [1, -1] if trough else [1]

    # Instantiate output
    npeak = 0
    fit = np.empty((nspec,0), dtype=float)
    cen = np.empty((nspec,0), dtype=float)
    err = np.empty((nspec,0), dtype=float)
    msk = np.empty((nspec,0), dtype=bool if bitmask is None else bitmask.minimum_dtype())

    # Get the smoothing kernel width and ensure it is odd
    median_kernel = None if trace_median_frac is None \
                        else int(np.ceil(nspec*trace_median_frac))//2 * 2 + 1

    # Identify and trace features in the image
    for i,(l,s) in enumerate(zip(label,sign)):

        # Identify the peaks
        log.info('Searching for peaks.')
        peak, _, _cen, _, _, best, _, _ \
                = arc.detect_lines(s*flux_smash_mean, cont_subtract=False, fwhm=fwhm_gaussian,
                                   input_thresh=peak_thresh, max_frac_fwhm=4.0,
                                   min_pkdist_frac_fwhm=min_pkdist_frac_fwhm, debug=show_peaks)

        if len(_cen) == 0 or not np.any(best):
            log.warning('No good {0}s found!'.format(l))
            continue
        log.info('Found {0} good {1}(s) in the rectified, collapsed image'.format(
                    len(_cen[best]),l))

        # Set the reference spatial locations to use for tracing the
        # detected peaks
        # TODO: Added this for a test case, not sure we should keep it
        # in the long run.
        _cen = _cen[best]
        loc = np.round(_cen).astype(int) 
        if peak_clip is not None:
            # Clip the peaks based on their amplitude as a stop-gap for
            # a detection threshold that may be too low. Only clip
            # aberrantly low values.
            clipped_peak = sigma_clip(peak[best], sigma_lower=peak_clip, sigma_higher=np.inf)
            peak_mask = np.ma.getmaskarray(clipped_peak)
            if np.any(peak_mask):
                log.warning('Clipping {0} detected peak(s) with aberrant amplitude(s).'.format(
                                np.sum(peak_mask)))
                loc = loc[np.logical_not(peak_mask)]
                _cen = _cen[np.logical_not(peak_mask)]

        # As the starting point for the iterative trace fitting, use
        # the input trace data at the positions of the detected peaks.
        # The trace at column `loc` is expected to pass through `loc`
        # at the reference spectral pixel. The offset of the trace is
        # to allow for non-integer measurements of the peak centroid.
        trace_peak = trace_map[:,loc] + (_cen-loc)[None,:]

        # Image to trace: flip when tracing the troughs and clip low
        # values
        # TODO: This 1 is drawn out of the ether; this is different
        # from what is done in prepare_sobel_for_trace
        _flux = np.clip(s*(flux - flux_median), 1, None)

        # Construct the trace mask
        trace_peak_bpm = np.zeros(trace_peak.shape, dtype=bool) if trace_thresh is None \
                            else build_trace_bpm(_flux, trace_peak, bpm=bpm, boxcar=fwhm_gaussian,
                                                 thresh=trace_thresh, median_kernel=median_kernel)

        # Remeasure and fit the trace using uniform weighting
        trace_peak, _cen, _err, _msk, _ \
                = fit_trace(_flux, trace_peak, order, ivar=ivar, bpm=bpm,
                            trace_bpm=trace_peak_bpm, fwhm=fwhm_uniform, maxshift=maxshift,
                            maxerror=maxerror, function=function, maxdev=maxdev, maxiter=maxiter,
                            niter=niter_uniform, bitmask=bitmask, debug=show_fits)

        # Reset the mask
        # TODO: Use or include `bad` resulting from fit_trace()?
        trace_peak_bpm = np.zeros(trace_peak.shape, dtype=bool) if trace_thresh is None \
                            else build_trace_bpm(_flux, trace_peak, bpm=bpm, boxcar=fwhm_gaussian,
                                                 thresh=trace_thresh, median_kernel=median_kernel)

        # Redo the measurements and trace fitting with Gaussian
        # weighting
        trace_peak, _cen, _err, _msk, _ \
                = fit_trace(_flux, trace_peak, order, ivar=ivar, bpm=bpm, trace_bpm=trace_peak_bpm,
                            weighting='gaussian', fwhm=fwhm_gaussian, maxshift=maxshift,
                            maxerror=maxerror, function=function, maxdev=maxdev, maxiter=maxiter,
                            niter=niter_gaussian, bitmask=bitmask, debug=show_fits)

        # Save the results
        fit = np.append(fit, trace_peak, axis=1)
        cen = np.append(cen, _cen, axis=1)
        err = np.append(err, _err, axis=1)
        msk = np.append(msk, _msk, axis=1)

        if i == 0:
            # Save the number of peaks (troughs are appended, if they're located)
            npeak = cen.shape[1]

    return fit, cen, err, msk, npeak


def _ndtr_antideriv(t):
    """
    Antiderivative of the standard normal cumulative distribution function.

    Parameters
    ----------
    t : `numpy.ndarray`_
        Argument.

    Returns
    -------
    `numpy.ndarray`_
        The antiderivative evaluated at ``t``.
    """
    return t * special.ndtr(t) + np.exp(-0.5 * t * t) / np.sqrt(2 * np.pi)


def _edge_model(u, cen, sig, side):
    """
    Pixel-integrated model of a slit edge.

    The edge is a step function convolved with a Gaussian (i.e. an error
    function), averaged over each pixel.

    Parameters
    ----------
    u : `numpy.ndarray`_
        Pixel centres, relative to the nominal position of the edge.
    cen : float
        Offset of the edge relative to its nominal position.
    sig : float
        Gaussian width of the edge, in pixels.
    side : int
        +1 for a left edge (the flux increases with ``u``), -1 for a right edge
        (the flux decreases with ``u``).

    Returns
    -------
    `numpy.ndarray`_
        The model (between 0 and 1) evaluated for each pixel.
    """
    return side * sig * (_ndtr_antideriv(side * (u + 0.5 - cen) / sig)
                         - _ndtr_antideriv(side * (u - 0.5 - cen) / sig))


def facing_edges(left, right, cross=1.):
    r"""
    Find the facing edges of the neighbouring slits.

    For each left edge, this is the closest right edge to its left (i.e. the
    right edge of the neighbouring slit on the left), and, for each right
    edge, the closest left edge to its right.  The edges are compared using
    their median spatial positions.  The left and right edges do not need to
    be paired into slits.

    Parameters
    ----------
    left : `numpy.ndarray`_
        Left edges, with shape :math:`(N_{\rm spec}, N_{\rm left})`.
    right : `numpy.ndarray`_
        Right edges, with shape :math:`(N_{\rm spec}, N_{\rm right})`.
    cross : float, optional
        A neighbouring edge can be on the wrong side of the edge by up to this
        number of pixels (e.g. for slits that touch).

    Returns
    -------
    left_nbr : `numpy.ma.MaskedArray`_
        For each left edge, the facing (right) edge of the neighbouring slit
        on the left; masked if there is none.  Same shape as ``left``.
    right_nbr : `numpy.ma.MaskedArray`_
        For each right edge, the facing (left) edge of the neighbouring slit
        on the right; masked if there is none.  Same shape as ``right``.
    """
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    left_nbr = np.ma.array(np.zeros(left.shape), mask=np.ones(left.shape, dtype=bool))
    right_nbr = np.ma.array(np.zeros(right.shape), mask=np.ones(right.shape, dtype=bool))
    if left.shape[1] == 0 or right.shape[1] == 0:
        return left_nbr, right_nbr
    lmed = np.median(left, axis=0)
    rmed = np.median(right, axis=0)
    for i in range(left.shape[1]):
        cand = np.where(rmed < lmed[i] + cross)[0]
        if cand.size > 0:
            # Assigning a value unmasks it
            left_nbr[:, i] = right[:, cand[np.argmax(rmed[cand])]]
    for i in range(right.shape[1]):
        cand = np.where(lmed > rmed[i] - cross)[0]
        if cand.size > 0:
            right_nbr[:, i] = left[:, cand[np.argmin(lmed[cand])]]
    return left_nbr, right_nbr


def _refine_edge_failed(reason, l_or_r, return_success):
    """
    Print a warning that an edge cannot be refined, and return the result of
    :func:`refine_edge` for this case (i.e. no shift, so the input edge is kept).

    Parameters
    ----------
    reason : str
        Why the edge cannot be refined.
    l_or_r : str
        Which edge ('left', 'right', 'l' or 'r').
    return_success : bool
        If True, also return the success flag (False).

    Returns
    -------
    float or tuple
        0, or ``(0., False)`` if ``return_success`` is True.
    """
    log.warning(f'{reason} The {l_or_r} edge is not refined (the input edge is kept).')
    return (0., False) if return_success else 0.


def _refine_edge_rss(u, fnorm, wgt, row_wgt, side, cen, sig, grad, sep=None, cen_nbr=0.):
    r"""
    Fit the model of a slit edge to the (normalised) flux around the edge in
    each spectral row, for :func:`refine_edge`.

    The model of each row is a linear function of the edge model (see
    :func:`_edge_model`, multiplied by a linear function to allow for a gradient
    of the slit illumination), i.e. with a free amplitude and background, plus,
    if ``sep`` is provided, a free amplitude times the model of the facing edge
    of the neighbouring slit.

    Parameters
    ----------
    u : `numpy.ndarray`_
        Pixel centres relative to the input edge, with shape
        :math:`(N_{\rm row}, N_{\rm pix})`.
    fnorm : `numpy.ndarray`_
        Normalised flux of each pixel (0 for masked pixels), with the same
        shape as ``u``.
    wgt : `numpy.ndarray`_
        Weight of each pixel (1 for good pixels, 0 for masked pixels), with the
        same shape as ``u``.
    row_wgt : `numpy.ndarray`_
        Weight of each row, with shape :math:`(N_{\rm row},)`.
    side : int
        +1 for a left edge, -1 for a right edge.
    cen : float
        Offset of the edge relative to the input edge.
    sig : float
        Gaussian width of the edge, in pixels.
    grad : float
        Gradient of the slit illumination, per pixel.
    sep : `numpy.ndarray`_, optional
        Separation of the facing edge of the neighbouring slit from the input
        edge in each row.  If None, the neighbouring slit is not modelled.
    cen_nbr : float, optional
        Offset of the facing edge of the neighbouring slit relative to its
        input position.  Only used if ``sep`` is provided.

    Returns
    -------
    rss : float
        Weighted residual sum of squares of all rows.
    amp : `numpy.ndarray`_
        Amplitude of the edge in each row that could be fit.
    """
    nwgt = np.sum(wgt, axis=1)
    sy = np.sum(wgt * fnorm, axis=1)
    syy = np.sum(wgt * fnorm ** 2, axis=1)
    model = _edge_model(u, cen, sig, side) * (1 + grad * side * (u - cen))
    if sep is None:
        sx = np.sum(wgt * model, axis=1)
        sxx = np.sum(wgt * model ** 2, axis=1)
        sxy = np.sum(wgt * model * fnorm, axis=1)
        det = nwgt * sxx - sx ** 2
        ok = (det > 1e-10) & (nwgt >= 4)
        amp = np.zeros(det.size)
        amp[ok] = (nwgt[ok] * sxy[ok] - sx[ok] * sy[ok]) / det[ok]
        bkg = np.zeros(det.size)
        bkg[ok] = (sy[ok] - amp[ok] * sx[ok]) / nwgt[ok]
        rss = syy - amp * sxy - bkg * sy
        return np.sum(row_wgt[ok] * rss[ok]), amp[ok]
    # The neighbouring slit is on the other side of its (facing) edge
    nbr = _edge_model(u - sep[:, None], cen_nbr, sig, -side)
    # Solve the (symmetric) normal equations of each row for the amplitudes of
    # the edge and of the neighbouring slit, and the background
    wm, wn = wgt * model, wgt * nbr
    s11, s12, s13 = np.sum(wm * model, axis=1), np.sum(wm * nbr, axis=1), np.sum(wm, axis=1)
    s22, s23, s33 = np.sum(wn * nbr, axis=1), np.sum(wn, axis=1), nwgt
    b1, b2, b3 = np.sum(wm * fnorm, axis=1), np.sum(wn * fnorm, axis=1), sy
    # A small regularisation, for the rows where the neighbouring slit does
    # not contribute
    reg = 1e-10 * np.maximum(s11 + s22 + s33, 1e-10)
    s11, s22, s33 = s11 + reg, s22 + reg, s33 + reg
    c11, c12, c13 = s22 * s33 - s23 ** 2, s13 * s23 - s12 * s33, s12 * s23 - s13 * s22
    c22, c23, c33 = s11 * s33 - s13 ** 2, s12 * s13 - s11 * s23, s11 * s22 - s12 ** 2
    det = s11 * c11 + s12 * c12 + s13 * c13
    ok = (nwgt >= 5) & (det > 0)
    with np.errstate(invalid='ignore', divide='ignore'):
        amp = (c11 * b1 + c12 * b2 + c13 * b3) / det
        amp_nbr = (c12 * b1 + c22 * b2 + c23 * b3) / det
        bkg = (c13 * b1 + c23 * b2 + c33 * b3) / det
    rss = syy - amp * b1 - amp_nbr * b2 - bkg * b3
    return np.sum(row_wgt[ok] * rss[ok]), amp[ok]


def _refine_edge_gap_ok(cen, cen_nbr, side, sep_med):
    """
    Check that the facing edge of the neighbouring slit remains on the
    off-slit side of the edge (by more than 0.5 pixels), for :func:`refine_edge`.

    Parameters
    ----------
    cen : float
        Offset of the edge relative to the input edge.
    cen_nbr : float
        Offset of the neighbouring edge relative to its input position.
    side : int
        +1 for a left edge, -1 for a right edge.
    sep_med : float or None
        Median separation of the neighbouring edge from the input edge.  If
        None, the neighbouring slit is not modelled, and the check passes.

    Returns
    -------
    bool
        True if the edges are in the right order.
    """
    return sep_med is None or side * (cen - sep_med - cen_nbr) > 0.5


def _refine_edge_merit(par, u, fnorm, wgt, row_wgt, side, search, sep, sep_med, penalty):
    """
    Merit function of the fit of :func:`refine_edge`.

    The parameters are outside their allowed ranges, and ``penalty`` is
    returned, if the offset of the edge (or of the facing edge of the
    neighbouring slit) is more than ``search + 0.5`` pixels, if the Gaussian
    width of the edge is outside 0.2--5 pixels (i.e. from a sharp edge to an
    edge that is blurred over about a dozen pixels), if the absolute gradient
    of the slit illumination is more than 0.2 (per pixel, relative to the flux
    step across the edge), or if the two edges cross (see
    :func:`_refine_edge_gap_ok`).

    Parameters
    ----------
    par : array-like
        Offset of the edge, logarithm of its width, gradient of the slit
        illumination, and (only if ``sep`` is provided) the offset of the
        facing edge of the neighbouring slit.
    u, fnorm, wgt, row_wgt, side, sep : various
        See :func:`_refine_edge_rss`.
    search : float
        Maximum shift of the edge (see :func:`refine_edge`).
    sep_med : float or None
        See :func:`_refine_edge_gap_ok`.
    penalty : float
        Value returned for parameters outside the allowed ranges.

    Returns
    -------
    float
        The weighted residual sum of squares (see :func:`_refine_edge_rss`),
        or ``penalty``.
    """
    # Allowed range of the Gaussian width (pixels) of the edge, and maximum
    # absolute gradient of the slit illumination; see the docstring
    sig_min, sig_max = 0.2, 5.0
    max_grad = 0.2
    sig = np.exp(par[1])
    cen_nbr = par[3] if sep is not None else 0.
    if np.abs(par[0]) > search + 0.5 or not sig_min <= sig <= sig_max \
            or np.abs(par[2]) > max_grad or np.abs(cen_nbr) > search + 0.5 \
            or not _refine_edge_gap_ok(par[0], cen_nbr, side, sep_med):
        return penalty
    return _refine_edge_rss(u, fnorm, wgt, row_wgt, side, par[0], sig, par[2], sep=sep,
                            cen_nbr=cen_nbr)[0]


def _refine_edge_significance(par, u, fnorm, wgt, row_wgt, side, rss_const, sep=None, step=0.05):
    r"""
    Significance of the detection of the edge fit by :func:`refine_edge`, and
    the uncertainty of its position.

    Because each row is weighted by the square of the flux step across the
    edge (see :func:`refine_edge`), the weighted residual sum of squares of the
    normalised flux is proportional to the residual sum of squares of the flux.
    The noise variance (in the same units) is estimated from the residuals of
    the best fit, :math:`s^2 = \chi^2/\nu`.  Compared to a constant flux in
    each row, the edge model has :math:`\Delta p` more free parameters, so,
    if there is no edge, :math:`\Delta\chi^2/s^2` follows a :math:`\chi^2`
    distribution with :math:`\Delta p` degrees of freedom.  The significance of
    the detection is therefore

    .. math::

        z = \frac{\Delta\chi^2/s^2 - \Delta p}{\sqrt{2\Delta p}}.

    The uncertainty of the position of the edge is computed from the curvature
    of :math:`\chi^2` as a function of the offset of the edge (with the other
    parameters fixed): :math:`\sigma^2 = 2 s^2 / (\partial^2\chi^2/\partial
    c^2)`.

    Parameters
    ----------
    par : array-like
        Best-fitting parameters (see :func:`_refine_edge_merit`).
    u, fnorm, wgt, row_wgt, side, sep : various
        See :func:`_refine_edge_rss`.
    rss_const : float
        Weighted residual sum of squares for a constant flux in each row.
    step : float, optional
        Step (in pixels) used to compute the curvature of :math:`\chi^2`.

    Returns
    -------
    z : float
        Significance of the detection, in standard deviations.
    err : float
        Uncertainty of the offset of the edge, in pixels.
    """
    sig = np.exp(par[1])
    cen_nbr = par[3] if sep is not None else 0.
    chisq = _refine_edge_rss(u, fnorm, wgt, row_wgt, side, par[0], sig, par[2], sep=sep,
                             cen_nbr=cen_nbr)[0]
    chisq_lo = _refine_edge_rss(u, fnorm, wgt, row_wgt, side, par[0] - step, sig, par[2],
                                sep=sep, cen_nbr=cen_nbr)[0]
    chisq_hi = _refine_edge_rss(u, fnorm, wgt, row_wgt, side, par[0] + step, sig, par[2],
                                sep=sep, cen_nbr=cen_nbr)[0]
    curv = (chisq_hi - 2 * chisq + chisq_lo) / step ** 2
    # Free parameters: an amplitude and a background in each row (plus the
    # amplitude of the neighbouring slit), and the global parameters
    nrow = fnorm.shape[0]
    npar_row = 2 if sep is None else 3
    dof = np.sum(wgt) - nrow * npar_row - len(par)
    dpar = nrow * (npar_row - 1) + len(par)
    if rss_const <= 0 or dof <= 0 or curv <= 0:
        return 0., np.inf
    if chisq <= 0:
        # A perfect fit (noiseless data)
        return np.inf, 0.
    s2 = chisq / dof
    z = ((rss_const - chisq) / s2 - dpar) / np.sqrt(2 * dpar)
    return z, np.sqrt(2 * s2 / curv)


def refine_edge(
    trcimg, bpm, edge, l_or_r, min_rows=10, search=2.0, rows=None, max_rows=1000,
    min_significance=10., max_error=0.1, neighbour=None, return_success=False
):
    """
    Refine the position of a slit edge.

    The refined edge is the position of the steepest flux gradient across the
    edge.  In each spectral row, the flux near the edge is modelled as an error
    function (i.e. a step function convolved with a Gaussian, integrated over
    each pixel; see :func:`_edge_model`), multiplied by a linear function to
    allow for a gradient of the slit illumination, with a free amplitude and
    background for each row, and a common offset, width (a Gaussian width of
    0.2--5 pixels) and gradient (at most 0.2 per pixel, relative to the flux
    step) for all rows.  The model is fit by least squares to all pixels within
    a few pixels of the edge (with each row weighted by the square of the flux
    step across the edge), and the best-fitting offset is the (sub-pixel) shift
    to apply to the edge.  Because the shape of the edge is modelled, the shift
    is accurately determined even if the edge is aligned with the detector
    columns (i.e. if all spectral rows sample the same pixel phases).  The edge
    is only considered to be detected if, compared to a constant flux in each
    row, the model is a significant improvement (by more than
    ``min_significance`` standard deviations), and the uncertainty of the shift
    is smaller than ``max_error`` pixels (see
    :func:`_refine_edge_significance`).  This also allows faint
    continuum-illuminated edges to be refined, provided that enough spectral
    rows are used.  Note that the uncertainty is a formal one, which assumes
    that the model describes the data.  This is not the case for edges that are
    only illuminated by emission lines that are tilted across the edge (e.g.
    the sky lines of a science frame, or an arc frame), whose refined position
    can depend on which spectral rows are used (see ``max_rows``).

    If the facing edge of the neighbouring slit (i.e. the right edge of the
    slit to the left of a left edge, or the left edge of the slit to the right
    of a right edge) is provided, and it is close enough to affect the pixels
    around the edge, the light of the neighbouring slit is also modelled, as a
    second error function with the same width, its own amplitude in each row,
    and its own offset.  Otherwise, the light of a neighbouring slit that is
    only a few pixels away biases the refined edge towards the centre of the
    slit.

    Only the spectral rows where the full window around the edge is on the
    detector are used.  This allows edges that are close to, or beyond, the
    edge of the detector (e.g. echelle orders at the edge of the detector).

    Parameters
    ----------
    trcimg : numpy.ndarray
        The image to use for defining the edge (e.g. a science or calibration frame).
    bpm : numpy.ndarray
        The bad pixel mask for the image. True = bad. If None, all pixels are
        assumed to be good.
    edge : numpy.ndarray
        The edge positions to refine. This should be the spatial positions of a single edge
    l_or_r : str
        Which edge to refine. Must be one of 'left', 'right', 'l', or 'r'. This is used to
        determine the sign of the flux step across the edge.
    min_rows : int, optional
        The minimum number of spectral rows that can be used to refine the edge.
        If fewer rows are available, the edge cannot be refined.
    search : float, optional
        The maximum shift (in pixels) of the edge.  If the best-fitting shift is
        larger, the edge cannot be refined.
    rows : numpy.ndarray, optional
        Boolean array, with one element per spectral row, selecting the rows to
        use (e.g. the spectral extent of the slit).  If None, all rows are used.
    max_rows : int, optional
        The maximum number of spectral rows to use.  If more rows are
        available, an evenly spaced subset is used, to limit the computation
        time.  For line-dominated images (e.g. arcs), a subset of fewer than
        about 1000 rows can miss the brightest rows of some lines, which makes
        the refined position less reliable.
    min_significance : float, optional
        The minimum significance (in standard deviations) of the detection of
        the edge: the improvement of the fit of the edge model over a constant
        flux in each row (see :func:`_refine_edge_significance`).  If the edge
        is detected at a lower significance, it cannot be refined.
    max_error : float, optional
        The maximum (formal) uncertainty, in pixels, of the refined position of
        the edge.  If the uncertainty is larger, the edge cannot be refined.
    neighbour : numpy.ndarray, numpy.ma.MaskedArray, optional
        The spatial positions (one per spectral row, like ``edge``) of the
        facing edge of the neighbouring slit; i.e. the right edge of the slit
        to the left of a left edge, or the left edge of the slit to the right
        of a right edge.  Rows where the neighbouring slit is not defined can
        be masked (see :func:`facing_edges`).  If None, or if the neighbouring
        slit is too far from the edge to affect the fit, its light is not
        modelled.
    return_success : bool, optional
        If True, also return a flag indicating whether the edge was refined.

    Returns
    -------
    shift : float
        The sub-pixel shift to apply to the edge position to refine it.  If the
        edge cannot be refined (e.g. the edge is not detected), a warning is
        printed and the shift is 0 (i.e. the input edge is kept).
    success : bool
        Only returned if ``return_success`` is True: True if the edge was
        refined.
    """
    if l_or_r not in ["left", "right", "l", "r"]:
        raise PypeItError("l_or_r must be one of 'left', 'right', 'l', or 'r'")

    # The flux increases (decreases) across a left (right) edge
    side = 1 if l_or_r in ["l", "left"] else -1
    nspec, nspat = trcimg.shape
    _edge = np.asarray(edge, dtype=float)
    # Half-width of the pixel window around the edge: the search range, plus a
    # few pixels to define the flux levels on either side of the edge
    hw = int(np.ceil(search)) + 3
    lo, hi = -hw, hw
    rnd_edge = np.round(np.where(np.isfinite(_edge), _edge, -1e10))

    # Separation of the facing edge of the neighbouring slit from the edge in
    # each row.  The neighbouring slit is only modelled if its edge is close
    # enough to affect the pixels around the edge, and on the off-slit side of
    # the edge (allowing for the input edges of very close slits to cross by
    # up to 1 pixel).  The window is then extended on that side, to include
    # the neighbouring edge and a few pixels beyond it, so that the light of
    # the neighbouring slit is well constrained.
    near = None
    if neighbour is not None:
        _neighbour = np.ma.asarray(neighbour, dtype=float)
        _sep = _neighbour.filled(0.) - _edge
        near = np.logical_not(np.ma.getmaskarray(_neighbour)) & (side * _sep < 1.) \
                    & (np.absolute(_sep) < hw + 4)
        if rows is not None:
            near &= np.asarray(rows, dtype=bool)
        if np.any(near):
            ext = max(hw, int(np.ceil(np.max(np.absolute(_sep[near])))) + 3)
            lo, hi = (-ext, hw) if side == 1 else (-hw, ext)
        else:
            near = None

    # Only use the spectral rows where the full window is on the detector
    valid = np.isfinite(_edge) & (rnd_edge + lo >= 0) & (rnd_edge + hi <= nspat - 1)
    if rows is not None:
        valid &= np.asarray(rows, dtype=bool)
    spec_idx = np.where(valid)[0]
    if spec_idx.size < min_rows:
        return _refine_edge_failed(f'The {l_or_r} edge is on the detector for only '
                                   f'{spec_idx.size} spectral rows (at least {min_rows} are '
                                   'required).', l_or_r, return_success)
    if spec_idx.size > max_rows:
        spec_idx = spec_idx[np.linspace(0, spec_idx.size - 1, max_rows).astype(int)]

    # Extract the pixels around the edge
    offsets = np.arange(lo, hi + 1)
    spat_idx = rnd_edge[spec_idx].astype(int)[:, None] + offsets[None, :]
    flux = trcimg[spec_idx[:, None], spat_idx].astype(float)
    gpm = np.isfinite(flux)
    if bpm is not None:
        gpm &= np.logical_not(bpm[spec_idx[:, None], spat_idx])
    # Pixel centres relative to the edge
    u = spat_idx - _edge[spec_idx, None]

    sep, sep_med = None, None
    if near is not None and np.any(near[spec_idx]):
        # In the rows without a neighbouring slit, it is placed far from the
        # window, so that its model is zero
        sep = np.where(near[spec_idx], _sep[spec_idx], -side * (hw + np.absolute(lo - hi) + 50.))
        sep_med = np.median(_sep[spec_idx][near[spec_idx]])

    # Normalise each row by the step in flux across the edge.  The on-slit
    # level is the mean of the outermost pixels on the slit side of the edge.
    # The off-slit level is the mean of the outermost pixels on the other side,
    # or, if the neighbouring slit is modelled, the mean of the faintest pixels
    # on that side (i.e. in the gap between the slits).
    # Rows without good pixels to define either level are not used.
    nout = 2
    _flux = np.where(gpm, flux, 0.)
    nleft = np.sum(gpm[:, :nout], axis=1)
    nright = np.sum(gpm[:, -nout:], axis=1)
    left_mean = np.sum(_flux[:, :nout], axis=1) / np.maximum(nleft, 1)
    right_mean = np.sum(_flux[:, -nout:], axis=1) / np.maximum(nright, 1)
    off, on = (left_mean, right_mean) if side == 1 else (right_mean, left_mean)
    noff, non = (nleft, nright) if side == 1 else (nright, nleft)
    off_ok = noff > 0
    if sep is not None:
        off_pix = side * offsets < 0
        off_ok = np.sum(gpm[:, off_pix], axis=1) >= nout
        # The faintest good pixels (the bad pixels are sorted to the end)
        off_side = np.sort(np.where(gpm, flux, np.inf)[:, off_pix], axis=1)
        off = np.where(off_ok, np.mean(off_side[:, :nout], axis=1), 0.)
    step = on - off
    use = (non > 0) & off_ok & (step > 0)
    if np.sum(use) < min_rows:
        return _refine_edge_failed(f'No flux step was found across the {l_or_r} edge.',
                                   l_or_r, return_success)
    fnorm = (flux[use] - off[use, None]) / step[use, None]
    gpm, u = gpm[use], u[use]
    if sep is not None:
        sep = sep[use]
    # Weight each row by the square of the flux step across the edge, so that
    # the rows with little flux (e.g. between arc lines) do not affect the fit
    row_wgt = step[use] ** 2 / np.median(step[use] ** 2)
    wgt = gpm.astype(float)
    fnorm = np.where(gpm, fnorm, 0.)
    # Residual sum of squares for a constant flux in each row
    nwgt = np.sum(wgt, axis=1)
    sy = np.sum(wgt * fnorm, axis=1)
    syy = np.sum(wgt * fnorm ** 2, axis=1)
    ok_rows = nwgt >= 4
    rss_const = np.sum(row_wgt[ok_rows] * (syy[ok_rows] - sy[ok_rows] ** 2 / nwgt[ok_rows]))

    # Coarse grid search for the offset and width of the edge (and the offset
    # of the neighbouring edge)
    nbr_grid = [0.] if sep is None else [-1., -0.5, 0., 0.5]

    best = (np.inf, 0., 1., 0.)
    for cen in np.arange(-search, search + 1e-6, 0.5):
        for sig in [0.5, 1.0, 2.0]:
            for cen_nbr in nbr_grid:
                if not _refine_edge_gap_ok(cen, cen_nbr, side, sep_med):
                    continue
                chisq = _refine_edge_rss(u, fnorm, wgt, row_wgt, side, cen, sig, 0., sep=sep,
                                         cen_nbr=cen_nbr)[0]
                if chisq < best[0]:
                    best = (chisq, cen, sig, cen_nbr)
    if not np.isfinite(best[0]):
        return _refine_edge_failed(f'The {l_or_r} edge could not be fit.', l_or_r,
                                   return_success)

    # Refine the fit, including the gradient of the slit illumination
    x0 = np.array([best[1], np.log(best[2]), 0.] + ([best[3]] if sep is not None else []))
    # The initial simplex spans about half of the steps of the grid search
    simplex_step = np.array([0.25, 0.3, 0.02] + ([0.25] if sep is not None else []))
    initial_simplex = np.vstack([x0, x0 + np.diag(simplex_step)])
    res = optimize.minimize(_refine_edge_merit, x0=x0, method='Nelder-Mead',
                            args=(u, fnorm, wgt, row_wgt, side, search, sep, sep_med,
                                  1e3 * (best[0] + 1.)),
                            options=dict(xatol=1e-3, fatol=1e-8 * (best[0] + 1.),
                                         maxiter=400 * len(x0), initial_simplex=initial_simplex))
    shift, sig, grad = res.x[0], np.exp(res.x[1]), res.x[2]
    cen_nbr = res.x[3] if sep is not None else 0.
    _, amp = _refine_edge_rss(u, fnorm, wgt, row_wgt, side, shift, sig, grad, sep=sep,
                              cen_nbr=cen_nbr)
    # Check the edge was detected, and the fit is reasonable
    signif, err = _refine_edge_significance(res.x, u, fnorm, wgt, row_wgt, side, rss_const,
                                            sep=sep)
    detected = signif > min_significance and err < max_error
    if not np.isfinite(shift) or np.abs(shift) > search or amp.size == 0 or np.median(amp) <= 0 \
            or not detected:
        return _refine_edge_failed(f'Refining the {l_or_r} edge failed (best-fitting shift = '
                                   f'{shift:.2f} pixels, detected at {signif:.1f} sigma, '
                                   f'uncertainty {err:.2f} pixels).', l_or_r, return_success)
    return (float(shift), True) if return_success else float(shift)


def parse_user_slits(add_slits, this_det, rm=False):
    """
    Parse the parset syntax for adding or removing slits

    Args:
        add_slits (str, list):
          Taken from the parset
        this_det (int):
          current detector
        rm (bool, optional):
          Remove instead of add?

    Returns:
        list or None:
          if list,  [[x0,x1,yrow]] for add (rm=False) with one or more entries
          if list,  [[xcen,yrow]] for rm=True with one or more entries

    """
    # Might not be a list yet (only a str)
    if not isinstance(add_slits, list):
        add_slits = [add_slits]
    #
    user_slits = []
    for islit in add_slits:
        # Add?
        if not rm:
            det, x0, x1, yrow = [int(ii) for ii in islit.split(':')]
            if det == this_det:
                user_slits.append([x0,x1,yrow])
        else: # Remove
            det, xcen, yrow = [int(ii) for ii in islit.split(':')]
            if det == this_det:
                user_slits.append([xcen,yrow])
    # Finish
    return None if len(user_slits) == 0 else user_slits


def find_missing_orders(cen, width_fit, gap_fit, tol=0.2):
    """
    Using simple models for the order width and order gap as a function of
    spatial position, identify orders missed by the automated tracing.

    Args:
        cen (`numpy.ndarray`_):
            The spatial pixel positions of the orders traced.
        width_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order width as a function of the order center.
        gap_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order gap *after* each order as a function of the order
            center.
        tol (:obj:`float`, optional):
            Fraction of the order width used as the tolerance to identify missed
            orders.

    Returns:
        :obj:`tuple`: Two arrays providing (1) the centers of all slit orders
        and (2) a boolean array selecting orders that were missed by the tracing
        algorithm.
    """
    # Start with the first order found
    c = [cen[0]]
    missing = [False]

    # Only interpolate; i.e., only iterate through the region covered by
    # successfully traced orders.
    i = 1
    while c[-1] < cen[-1]:
        # Calculate where the model would predict the next order to land and add
        # it to the list of centers.
        l = width_fit.eval(c[-1])
        c += [c[-1] + l + gap_fit.eval(c[-1])]
        # Determine if its missing
        missing += [True if i >= len(cen) else np.absolute(c[-1] - cen[i]) > tol*l]
        if not missing[-1]:
            # If not, reset the center to the measured value and increment the
            # array index
            c[-1] = cen[i]
            i += 1
    # Return arrays
    return np.array(c), np.array(missing)


def predicted_center_difference(lower_spat, spat, width_fit, gap_fit):
    """
    Return the difference between the predicted and true location of an order
    center.

    This is specifically implemented for :func:`extrapolate_orders` and its use
    of an optimization algorithm to extrapolate the order locations to *lower*
    spatial pixel values.

    Args:
        lower_spat (`numpy.ndarray`_):
            Optimization parameter.  Must be an array with a single element
            giving the predicted spatial location of the order toward lower
            spatial pixels compared to the known order (``true``).
        spat (:obj:`float`):
            The true spatial location of the known order.
        width_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order width as a function of the order center.
        gap_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order gap *after* each order as a function of the order
            center.

    Returns:
        :obj:`float`: The absolute value of the difference between the
        prediction and the measure location of the order.
    """
    test_spat = lower_spat[0] + width_fit.eval(lower_spat[0]) + gap_fit.eval(lower_spat[0])
    return np.absolute(spat - test_spat)


def extrapolate_prev_order(cen, width_fit, gap_fit, tol=0.01):
    """
    Predict the location of the order to the spatial left (lower spatial pixel
    numbers) of the order center provided.

    This is largely a support function for :func:`extrapolate_orders`.

    Args:
        cen (:obj:`float`):
            Center of the known order.
        width_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order width as a function of the order center.
        gap_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order gap *after* each order as a function of the order
            center.
        tol (:obj:`float`, optional):
            Tolerance used when optimizing the order locations predicted toward
            lower spatial pixels.

    Returns:
        :obj:`float`: Predicted center of the previous order.
    """
    # Guess the position of the previous order
    w = width_fit.eval(cen)
    guess = np.array([cen - w - gap_fit.eval(cen)])
    # Set the bounds based on this guess and the expected order width
    bounds = optimize.Bounds(lb=guess - w/2, ub=guess + w/2)
    # Optimize the spatial position
    res = optimize.minimize(predicted_center_difference, guess,
                            args=(cen, width_fit, gap_fit),
                            method='trust-constr', jac='2-point', bounds=bounds, tol=tol)    
    return res.x[0]


def extrapolate_orders(cen, width_fit, gap_fit, min_spat, max_spat, tol=0.01, bracket=False):
    """
    Predict the locations of additional orders by extrapolation.

    Order centers are only predicted for those that fall between a minimum and
    maximum spatial pixel value (see ``min_spat`` and ``max_spat``).

    The models of the order width and gap are defined such that the location of
    the orders are :math:`c_{i+1} = c_i + w_i + g_i`.  Extrapolation toward
    larger spatial positions is, therefore, trivial.  Toward smaller pixels,
    :math:`c_i` is unknown and the width and gap models are not required to be
    linear; we use a simple minimiation algorithm to optimize the extrapolated
    values so that the order location model is accurate (see ``tol``).

    Args:
        cen (`numpy.ndarray`_):
            The spatial pixel positions of the orders traced.
        width_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order width as a function of the order center.
        gap_fit (:class:`~pypeit.core.fitting.PypeItFit`):
            Model of the order gap *after* each order as a function of the order
            center.
        min_spat (:obj:`float`):
            The minimum spatial pixel for the extrapolation range.
        max_spat (:obj:`float`):
            The maximum spatial pixel for the extrapolation range.
        tol (:obj:`float`, optional):
            Tolerance used when optimizing the order locations predicted toward
            lower spatial pixels.
        bracket (:obj:`bool`, optional):
            Bracket the added orders with one additional order on either side.
            This can be useful for dealing with predicted overlap.

    Returns:
        :obj:`tuple`: Two arrays with orders centers (1) below the first and (2)
        above the last measured center.  One or both of the arrays can be empty
        if extrapolation leads to no orders outside the specified minimum and
        maximum spatial range (``min_spat``, ``max_spat``).
    """
    # Extrapolate toward lower spatial positions
    lower_spat = [cen[0]]
    while lower_spat[-1] > min_spat:
        lower_spat += [extrapolate_prev_order(lower_spat[-1], width_fit, gap_fit, tol=tol)]

    # Extrapolate toward larger spatial positions
    upper_spat = [cen[-1]]
    while upper_spat[-1] < max_spat:
        upper_spat += [upper_spat[-1] + width_fit.eval(upper_spat[-1]) 
                        + gap_fit.eval(upper_spat[-1])]

    # Return arrays after removing the first spatial position because it is a
    # repeat of the input.  If not bracketting, also remove the last point
    # because it will be outside the minimum or maximum spatial position (set by
    # min_spat, max_spat).
    if bracket:
        return np.array(lower_spat[-1:0:-1]), np.array(upper_spat[1:])
    return np.array(lower_spat[-2:0:-1]), np.array(upper_spat[1:-1])
    



