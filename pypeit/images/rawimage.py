""" Object to load and process a single raw image

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

import os
import inspect
from copy import deepcopy

from IPython import embed

import numpy as np

from astropy import stats
from pypeit import log
from pypeit import PypeItError
from pypeit import qa
from pypeit.core import arc
from pypeit.core import parse
from pypeit.core import procimg
from pypeit.core import flat
from pypeit.core import flexure
from pypeit.core import scattlight
from pypeit.core.mosaic import build_image_mosaic
from pypeit.core.mosaic import build_image_mosaic_transform
from pypeit.images import pypeitimage
from pypeit import utils
from pypeit.display import display
from pypeit import outputfiles
from pathlib import Path

# TODO: I don't understand why we have some of these attributes.  E.g., why do
# we need both hdu and headarr?
class RawImage:
    """
    Class to load and process raw images.

    Generally speaking, this class should only be used as follows:

    .. code-block:: python

        # Load the raw data and prepare the object
        rawImage = RawImage(file, spectrograph, det)
        pypeitImage = rawImage.process(par)

    modulo details of the keyword arguments in
    :func:`~pypeit.images.rawimage.RawImage.process`.  The class has many
    methods that handle each step of the processing but the order of these steps
    matters, meaning they're not guaranteed to succeed if done out of order.
    This is most relevant when processing multiple detector images into an image
    mosaic; see :func:`process`.

    Args:
        ifile (:obj:`str`):
            File with the data.
        spectrograph (:class:`~pypeit.spectrographs.spectrograph.Spectrograph`):
            The spectrograph from which the data was collected.
        det (:obj:`int`, :obj:`tuple`):
            1-indexed detector(s) to read.  An image mosaic is selected using a
            :obj:`tuple` with the detectors in the mosaic, which must be one of
            the allowed mosaics returned by
            :func:`~pypeit.spectrographs.spectrograph.Spectrograph.allowed_mosaics`.

    Attributes:
        filename (:obj:`str`):
            Original file name with the data.
        spectrograph (:class:`~pypeit.spectrographs.spectrograph.Spectrograph`):
            Spectrograph instance with the instrument-specific properties and
            methods.
        det (:obj:`int`, :obj:`tuple`):
            1-indexed detector number(s); see class argument.
        detector (:class:`~pypeit.images.detector_container.DetectorContainer`, :class:`~pypeit.images.mosaic.Mosaic`):
            Mosaic/Detector characteristics
        rawimage (`numpy.ndarray`_):
            The raw, not trimmed or reoriented, image data for the detector(s).
            Undefined (non-finite) raw values are replaced by 0; see
            :attr:`raw_undef`.
        raw_undef (`numpy.ndarray`_):
            Boolean array flagging pixels with undefined (non-finite) values in
            the raw image data.  Note that FITS ``BLANK`` values are ignored
            when reading raw data (see :func:`~pypeit.io.fits_open`), so they
            are *not* flagged.  This array is trimmed, reoriented, and mosaiced
            along with :attr:`image`.  The flagged pixels are excluded from the
            overscan statistics and flagged as ``BPM`` and ``IS_NAN`` in the
            processed image.
        hdu (`astropy.io.fits.HDUList`_):
            The full list of HDUs provided by :attr:`filename`.
        exptime (:obj:`float`):
            Frame exposure time in seconds.
        rawdatasec_img (`numpy.ndarray`_):
            The original, not trimmed or reoriented, image identifying which
            amplifier was used to read each section of the raw image.
        oscansec_img (`numpy.ndarray`_):
            The original, not trimmed or reoriented, image identifying the
            overscan regions in the raw image read by each amplifier.
        headarr (:obj:`list`):
            A list of `astropy.io.fits.Header`_ objects with the headers for all
            extensions in :attr:`hdu`.
        image (`numpy.ndarray`_):
            The processed image.  This starts as identical to :attr:`rawimage`
            and then altered by the processing steps; see :func:`process`.
        ronoise (:obj:`list`):
            The readnoise (in e-/ADU) for each of the detector amplifiers.
        par (:class:`~pypeit.par.pypeitpar.ProcessImagesPar`):
            Parameters that dictate the processing of the images.
        ivar (`numpy.ndarray`_):
            The inverse variance of :attr:`image`, the processed image.
        rn2img (`numpy.ndarray`_):
            The readnoise variance image.
        proc_var (`numpy.ndarray`_):
            The sum of the variance components added by the image processing;
            i.e., the error in the overscan subtraction, bias subtraction, etc.
        base_var (`numpy.ndarray`_):
            The base-level variance in the processed image.  See
            :func:`~pypeit.core.procimg.base_variance`.
        var (`numpy.ndarray`_):
            The aggregate variance in the processed image.  This is the primary
            array used during :func:`process` to track uncertainties;
            :attr:`ivar` is created by inverting this at the end of the
            processing method.
        steps (:obj:`dict`):
            Dictionary containing a set of booleans that track the processing
            steps that have been performed.
        datasec_img (`numpy.ndarray`_):
            Image identifying which amplifier was used to read each section of
            the *processed* image.
        spat_flexure_shift (:obj:`float`):
            The spatial flexure shift in pixels, if calculated
    """

    @staticmethod
    def get_instance(ifile, spectrograph, det):
        """
        Instantiate and return the :class:`RawImage` subclass appropriate for
        the provided spectrograph.

        Args:
            ifile (:obj:`str`):
                File with the data.
            spectrograph (:class:`~pypeit.spectrographs.spectrograph.Spectrograph`):
                The spectrograph from which the data was collected.
            det (:obj:`int`, :obj:`tuple`):
                1-indexed detector(s) to read.  An image mosaic is selected using a
                :obj:`tuple` with the detectors in the mosaic, which must be one of
                the allowed mosaics returned by
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.allowed_mosaics`.
        Returns:
            :class:`RawImage`: The appropriate subclass instance.
        """
        if spectrograph.pypeline == 'NIRSpecSlit':
            return NIRSpecRawImage(ifile, spectrograph, det)
        return RawImage(ifile, spectrograph, det)

    def __init__(self, ifile, spectrograph, det):

        # Required parameters
        self.filename = ifile
        self.spectrograph = spectrograph
        self.det = det

        # Load the raw image and the other items of interest
        self.detector, self.rawimage, self.hdu, self.exptime, self.rawdatasec_img, \
                self.oscansec_img = self.spectrograph.get_rawimage(self.filename, self.det)

        # NOTE: The binning is expected to be the same for all images in a
        # mosaic, but it's left to the raw image reader for each spectrograph.
        # See, e.g., gemini_gmos.

        # Number of loaded images (needed in case the raw image is used to
        # create a mosaic)
        self.nimg = 1 if self.rawimage.ndim == 2 else self.rawimage.shape[0]

        # Re-package so that, independent of whether or not the image is a
        # detector mosaic, the attributes are all organized with the number of
        # detectors along their first axis.
        if self.nimg > 1:
            self.mosaic = self.detector
            self.detector = self.mosaic.detectors
        else:
            self.mosaic = None
            self.detector = np.array([self.detector])
            self.rawimage = np.expand_dims(self.rawimage, 0)
            self.rawdatasec_img = np.expand_dims(self.rawdatasec_img, 0)
            self.oscansec_img = np.expand_dims(self.oscansec_img, 0)

        # Identify undefined (non-finite) raw pixel values.  These pixels are
        # given a finite placeholder value (0), excluded from the overscan
        # statistics, and flagged as bad pixels (BPM and IS_NAN) in the
        # processed image.  NOTE: FITS BLANK values are ignored when reading
        # raw data (see io.fits_open), so they are not flagged here.
        self.raw_undef = np.logical_not(np.isfinite(self.rawimage))
        if np.any(self.raw_undef):
            log.warning(
                f'{np.sum(self.raw_undef)} raw pixel values in {os.path.basename(self.filename)} '
                'are undefined (not finite); these will be masked.'
            )
            self.rawimage = np.where(self.raw_undef, 0., self.rawimage)

        # Grab items from rawImage (for convenience and for processing)
        #   Could just keep rawImage in the object, if preferred
        # TODO: Why do we need to deepcopy this?
        self.headarr = deepcopy(self.spectrograph.get_headarr(self.hdu))

        # Key attributes
        self.image = self.rawimage.copy()
        self.datasec_img = self.rawdatasec_img.copy()
        # NOTE: Prevent estimate_readnoise() from altering self.detector using
        # deepcopy
        self.ronoise = np.array([deepcopy(d['ronoise']) for d in self.detector])

        # Attributes
        self.par = None
        self.ivar = None
        self.rn2img = None
        self.dark = None
        self.dark_var = None
        self.proc_var = None
        self.base_var = None
        self.spat_flexure_shift = None
        self.img_scale = None
        self.det_img = None
        self._bpm = None
        # jwst specific attributes
        self.dq = None

        # All possible processing steps.  NOTE: These have to match the
        # method/function names.  Their order here matches there execution order
        # in self.process(), but that's not necessary.
        self.steps = dict(apply_gain=False,
                          subtract_pattern=False,
                          subtract_overscan=False,
                          correct_nonlinear=False,
                          subtract_continuum=False,
                          subtract_scattlight=False,
                          trim=False,
                          orient=False,
                          subtract_bias=False,
                          subtract_dark=False,
                          build_mosaic=False,
                          spatial_flexure_shift=False,
                          flatfield=False)

    @property
    def shape(self):
        return () if self.image is None else self.image.shape

    @property
    def bpm(self):
        """
        Generate and return the bad pixel mask for this image.

        .. warning::

            BPMs are for processed (e.g. trimmed, rotated) images only!

        Returns:
            `numpy.ndarray`_:  Bad pixel mask with a bad pixel = 1

        """
        if self._bpm is None:
            # TODO: Pass msbias if there is one?  Only if `bpm_usebias` is
            # true in the calibrations parameter set, but we don't have access
            # to that here.  Add it as a parameter of ProcessImagesPar?
            self._bpm = self.spectrograph.bpm(self.filename, self.det, shape=self.image.shape[1:])
            if self.nimg == 1:
                self._bpm = np.expand_dims(self._bpm, 0)
        return self._bpm

    @property
    def use_flat(self):
        """
        Return a flag setting if the flat data should be used in the image
        processing.
        """
        if self.par is None:
            return False
        # TODO: At the moment, we can only perform any of the flat-field
        # corrections if we are applying the pixel-flat correction.
#        return self.par['use_pixelflat'] or self.par['use_specillum'] or self.par['use_illumflat']
        return self.par['use_pixelflat']

    @property
    def use_slits(self):
        """
        Return a flag setting if the slit-edge traces should be used in the
        image processing.  The slits are required if a spatial flexure
        correction is requested and/or when the slit-illumination profile is
        removed.
        """
        if self.par is None:
            return False
        return self.par['spat_flexure_correct'] or (self.use_flat and self.par['use_illumflat'])

    def apply_gain(self, force=False):
        """
        Use the gain to convert images from ADUs to electrons/counts.

        Conversion applied to :attr:`image, :attr:`var`, and :attr:`rn2img`.

        Args:
            force (:obj:`bool`, optional):
                Force the gain to be applied to the image, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already applied
            log.warning('Gain was already applied.')
            return

        # Have the images been trimmed?
        not_trimmed = self.rawimage.shape is not None and self.image.shape == self.rawimage.shape

        # Construct an image with the gain in each pixel
        gain = [None]*self.nimg
        for i in range(self.nimg):
            # Behavior needs to be different if the image has been trimmed or not
            gain[i] = procimg.gain_frame(self.datasec_img[i],
                                         np.atleast_1d(self.detector[i]['gain']))
            if not_trimmed:
                # Image is raw, so need to include overscan sections
                # TODO: This only works assuming that there is *no* overlap between
                # oscansec_img and datasec_img.  There shouldn't be, but the code
                # doesn't check this...
                gain[i] += procimg.gain_frame(self.oscansec_img[i],
                                              np.atleast_1d(self.detector[i]['gain']))
            # Set gain to 1 outside of the datasec and oscansec sections.
            gain[i][gain[i]==0] = 1
        # Convert from DN to counts
        self.image *= np.array(gain)

        for header in self.headarr:
            header['BUNIT'] = ('electron', 'Units of the processed image')

        # NOTE: In ``process``, ``apply_gain`` is called first, meaning that all
        # the variance arrays should be None.
        self.steps[step] = True

    def build_ivar(self):
        """
        Generate the inverse variance in the image.

        This is a simple wrapper for :func:`~pypeit.core.procimg.base_variance`
        and :func:`~pypeit.core.procimg.variance_model`.

        Returns:
            `numpy.ndarray`_: The inverse variance in the image.
        """
        if self.dark is None and self.par['shot_noise']:
            raise PypeItError('Dark image has not been created!  Run build_dark.')
        _dark = self.dark if self.par['shot_noise'] else None
        _counts = self.image if self.par['shot_noise'] else None
        # NOTE: self.dark is expected to be in *counts*.  This means that
        # procimg.base_variance should be called with exptime=None.  If the
        # exposure time is provided, the units of the dark current are expected
        # to be in e-/hr!
        self.base_var = procimg.base_variance(self.rn2img, darkcurr=_dark, #exptime=self.exptime,
                                              proc_var=self.proc_var, count_scale=self.img_scale)
        var = procimg.variance_model(self.base_var, counts=_counts, count_scale=self.img_scale,
                                     noise_floor=self.par['noise_floor'])
        return utils.inverse(var)

    def correct_nonlinear(self):
        """
        Apply a non-linear correction to the image.

        This is a simple wrapper for :func:`~pypeit.core.procimg.nonlinear_counts`.
        """
        step = inspect.stack()[0][3]
        if self.steps[step]:
            # Already applied
            log.warning('Non-linear correction was already applied.')
            return

        inim = self.image.copy()
        for ii in range(self.nimg):
            # Correct the image for non-linearity. Note that the variance image is not changed here.
            self.image[ii, ...] = procimg.nonlinear_counts(self.image[ii, ...], self.datasec_img[ii, ...]-1,
                                                           self.par['correct_nonlinear'])

        self.steps[step] = True

    def estimate_readnoise(self):
        r"""
        Estimate the readnoise (in electrons) based on the overscan regions of
        the image.

        If the readnoise is not known for any of the amplifiers (i.e., if
        :attr:`ronoise` is :math:`\leq 0`) or if explicitly requested using the
        ``empirical_rn`` parameter, the function estimates it using the standard
        deviation in the overscan region.

        .. warning::

            This function edits :attr:`ronoise` in place.
        """
        if self.oscansec_img.shape != self.image.shape:
            raise PypeItError('Must estimate readnoise before trimming the image.')
        for i in range(self.nimg):
            for amp in range(len(self.ronoise[i])):
                if self.ronoise[i,amp] > 0 and not self.par['empirical_rn']:
                    # Skip if the readnoise is defined and the empirical readnoise
                    # estimate was not explicitly requested.
                    continue
                if not np.any(self.oscansec_img[i]==amp+1):
                    raise PypeItError(f'Cannot estimate readnoise for amplifier {amp+1}.  Raw image '
                               'has no overscan region!')
                gain = 1. if self.steps['apply_gain'] else self.detector[i]['gain'][amp]
                indx = (self.oscansec_img[i] == amp+1) & np.logical_not(self.raw_undef[i])
                biaspix = self.image[i,indx] * gain
                self.ronoise[i,amp] = stats.sigma_clipped_stats(biaspix, sigma=5)[-1]
                log.info(f'Estimated readnoise of amplifier {amp+1} = '
                          f'{self.ronoise[i,amp]:.3f} e-')

    def build_rn2img(self, units='e-', digitization=False):
        """
        Generate the model readnoise variance image (:attr:`rn2img`).

        This is primarily a wrapper for :func:`~pypeit.core.procimg.rn2_frame`.

        Args:
            units (:obj:`str`, optional):
                Units for the output variance.  Options are ``'e-'`` for
                variance in square electrons (counts) or ``'ADU'`` for square
                ADU.
            digitization (:obj:`bool`, optional):
                Include digitization error in the calculation.

        Returns:
            `numpy.ndarray`_: Readnoise variance image.
        """
        if not np.all(self.ronoise > 0):
            # TODO: Consider just calling estimate_readnoise here...
            raise PypeItError('Some readnoise values <=0; first call estimate_readnoise.')

        # Have the images been trimmed?
        not_trimmed = self.rawimage.shape is not None and self.image.shape == self.rawimage.shape

        rn2 = [None]*self.nimg
        for i in range(self.nimg):
            # Compute and return the readnoise variance image 
            rn2[i] = procimg.rn2_frame(self.datasec_img[i], self.ronoise[i], units=units,
                                       gain=self.detector[i]['gain'], digitization=digitization)
            # TODO: Could also check if steps['trim'] is true.  Is either better or worse?
            if not_trimmed and np.any(self.oscansec_img[i] > 0):
                # Image is raw, so need to include overscan sections
                # TODO: This only works assuming that there is *no* overlap between
                # oscansec_img and datasec_img.  There shouldn't be, but the code
                # doesn't check this...
                rn2[i] += procimg.rn2_frame(self.oscansec_img[i], self.ronoise[i], units=units,
                                            gain=self.detector[i]['gain'],
                                            digitization=digitization)
        return np.array(rn2)

    def process(self, par, bpm=None, scattlight=None, flatimages=None, bias=None, slits=None, dark=None,
                mosaic=False, slit_slices=None, slit_platescale=None, slit_units=None,
                debug=False):
        """
        Process the data.

        See further discussion of :ref:`image_proc` in ``PypeIt``.

        The processing steps used (depending on the parameter toggling in
        :attr:`par`), in the order they will be applied are:

            #. :func:`apply_gain`: The first step is to convert the image units
               from ADU to electrons, amp by amp, using the gain provided by the
               :class:`~pypeit.images.detector_container.DetectorContainer`
               instance(s) for each
               :class:`~pypeit.spectrographs.spectrograph.Spectrograph`
               subclass.

            #. :func:`subtract_pattern`: Analyze and subtract sinusoidal pattern
               noise from the image; see
               :func:`~pypeit.core.procimg.subtract_pattern`.

            #. :func:`build_rn2img`: Construct the readnoise variance image,
               which includes readnoise and digitization error.  If any of the
               amplifiers on the detector do not have a measured readnoise or if
               explicitly requested using the ``empirical_rn`` parameter, the
               readnoise is estimated using :func:`estimate_readnoise`.
            
            #. :func:`subtract_overscan`: Use the detector overscan region to
               measure and subtract the frame-dependent bias level along the
               readout direction.

            #. :func:`trim`: Trim the image to include the data regions only
               (i.e. remove the overscan).

            #. :func:`orient`: Orient the image in the PypeIt orientation ---
               spectral coordinates ordered along the first axis and spatial
               coordinates ordered along the second, ``(spec, spat)`` --- with
               blue to red going from small pixel numbers to large.

            #. :func:`subtract_bias`: Subtract the processed bias image.  The
               shape and orientation of the bias image must match the
               *processed* image.  I.e., if you trim and orient this image, you
               must also have trimmed and oriented the bias frames.

            #. :func:`build_dark`: Create dark-current images using both the
               tabulated dark-current value for each detector and any directly
               observed dark images.  The shape and orientation of the observed
               dark image must match the *processed* image.  I.e., if you trim
               and orient this image, you must also have trimmed and oriented
               the dark frames.  To scale the dark image by the ratio of the
               exposure times to ensure the counts/s in the dark are removed
               from the image being processed, set the ``dark_expscale``
               parameter to true.

            #. :func:`subtract_dark`: Subtract the processed dark image and
               propagate any error.

            #. :func:`build_mosaic`: If data from multiple detectors are being
               processed as components of a detector mosaic, this resamples the
               individual images into a single image mosaic.  The current
               "resampling" scheme is restricted to nearest grid-point
               interpolation; see .  The placement of this step is important in that
               all of the previous corrections (overscan, trim, orientation,
               bias- and dark-subtraction) are done on the individual detector
               images.  However, after this point, we potentially need the slits
               and flat-field images which are *only defined in the mosaic
               frame*.  Because of this, bias and dark frames should *never* be
               reformatted into a mosaic.

            #. :func:`spatial_flexure_shift`: Measure any spatial shift due to
               flexure.

            #. :func:`subtract_scattlight`: Generate a model of the scattered light
               contribution and subtract it.

            #. :func:`flatfield`: Divide by the pixel-to-pixel, spatial and
               spectral response functions.

            #. :func:`build_ivar`: Construct a model estimate of the variance in
               the image based in the readnoise, errors from the additive
               processing steps, shot-noise from the observed counts (see the
               ``shot_noise`` parameter), a rescaling due to the flat-field
               correction, and a noise floor that sets a maximum S/N per pixel
               (see the ``noise_floor`` parameter); see
               :func:`~pypeit.core.procimg.variance_model`.

            #. :func:`~pypeit.images.pypeitimage.PypeItImage.build_crmask`:
               Generate a cosmic-ray mask

        Args:
            par (:class:`~pypeit.par.pypeitpar.ProcessImagesPar`):
                Parameters that dictate the processing of the images.  See
                :class:`pypeit.par.pypeitpar.ProcessImagesPar` for the
                defaults.
            bpm (`numpy.ndarray`_, optional):
                The bad-pixel mask.  This is used to *overwrite* the default
                bad-pixel mask for this spectrograph.  The shape must match a
                trimmed and oriented processed image.
            scattlight (:class:`~pypeit.scattlight.ScatteredLight`, optional):
                Scattered light model to be used to determine scattered light.
            flatimages (:class:`~pypeit.flatfield.FlatImages`, optional):
                Flat-field images used to apply flat-field corrections.
            bias (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                Bias image for bias subtraction.
            slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
                Used to calculate spatial flexure between the image and the
                slits, if requested via the ``spat_flexure_correct`` parameter
                in :attr:`par`; see
                :func:`~pypeit.core.flexure.spat_flexure_shift`.  Also used to
                construct the slit illumination profile, if requested via the
                ``use_illumflat`` parameter in :attr:`par`; see
                :func:`~pypeit.flatfield.FlatImages.fit2illumflat`.
            dark (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                Dark image.
            mosaic (:obj:`bool`, optional):
                When processing multiple detectors, resample the images into a
                mosaic.  If flats or slits are provided (and used), this *must*
                be true because these objects are always defined in the mosaic
                frame.
            slit_slices (:obj:`list`, optional):
                List of ``(spat_start, spat_end, spec_start, spec_end)`` tuples
                (0-indexed, exclusive end) giving the bounding box of the slit
                in the full detector pixel frame, one entry per detector.  Only
                used by :class:`NIRSpecRawImage`.
            slit_platescale (:obj:`float`, optional):
                Along-slit platescale (arcsec/pixel) of the slit being
                processed, which replaces the nominal platescale of the
                detector(s).  Only used by :class:`NIRSpecRawImage`.
            slit_units (:obj:`str`, optional):
                Units of the flat-fielded image of the slit being processed.
                Only used by :class:`NIRSpecRawImage`.
            debug (:obj:`bool`, optional):
                Run in debug mode.

        Returns:
            :class:`~pypeit.images.pypeitimage.PypeItImage`: The processed
            image.
        """
        # TODO: Reset steps to all be false at the beginning of the function?
        # If we're careful with book-keeping of the attributes (i.e., resetting
        # image to rawimage, etc), calling process multiple times could be a way
        # for developers to *re*process an image multiple times from scratch
        # with different parameters to test changes.

        # Set input to attributes
        self.par = par
        if bpm is not None:
            self._bpm = bpm
            if self._bpm.ndim == 2:
                self._bpm = np.expand_dims(self._bpm, 0)

        # Check the input
        if self.par['use_biasimage'] and bias is None:
            raise PypeItError('No bias available for bias subtraction!')
        if self.par['use_darkimage'] and dark is None:
            raise PypeItError('No dark available for dark subtraction!')
        if self.par['subtract_scattlight'] and scattlight is None \
                and self.par['scattlight']['method'] not in ['frame', 'archive', 'gaps']:
            raise PypeItError('Scattered light subtraction requested, but scattered light model not provided.')
        if self.par['spat_flexure_correct'] and slits is None:
            raise PypeItError('Spatial flexure correction requested but no slits provided.')
        if self.use_flat and flatimages is None:
            raise PypeItError('Flat-field corrections requested but no flat-field images generated '
                       'or provided.  Make sure you have flat-field images in your PypeIt file!')
        if self.use_slits and slits is None:
            # TODO: I think this should only happen as a developer error, not a
            # user error, but I'm not sure.
            raise PypeItError('Processing steps requested that require slit-edge traces, but they were '
                       'not provided!')
        if self.nimg > 1 and not mosaic and (self.use_flat or self.use_slits):
            raise PypeItError('Mosaicing must be performed if multiple detectors are processed and '
                       'either flat-fielding or spatial flexure corrections are applied.')
        if self.nimg == 1 and mosaic:
            log.warning('Only processing a single detector; mosaicing is ignored.')

        fname_txt = (
            '\n' + '\n'.join([Path(f).name for f in self.filename])
            if isinstance(self.filename, list) else Path(self.filename).name
        )
        log.info(f'Performing basic image processing on {fname_txt}')
        # TODO: Checking for bit saturation should be done here.

        #   - Convert from ADU to electron counts.
        if self.par['apply_gain']:
            self.apply_gain()

        # Apply additive corrections.  The order matters and is fixed.
        #
        #   - Subtract any fixed pattern defined for the instrument.  NOTE: This
        #     step *must* be done before subtract_overscan
        if self.par['use_pattern']:
            self.subtract_pattern()

        #   - Estimate the readnoise using the overscan regions.  NOTE: This
        #     needs to be done *after* any pattern subtraction.
        if self.par['empirical_rn'] or not np.all(self.ronoise > 0):
            self.estimate_readnoise()

        #   - Initialize the variance images.  Starts with the shape and
        #     orientation of the raw image.  Note that the readnoise variance
        #     and "process" variance images are kept separate because they are
        #     used again when modeling the noise during object extraction.
        self.rn2img = self.build_rn2img()
        self.proc_var = np.zeros(self.rn2img.shape, dtype=float)

        #   - Subtract the overscan.  Uncertainty from the overscan subtraction
        #     is added to the variance.
        if self.par['use_overscan']:
            self.subtract_overscan()

        # TODO: Do we need to keep trim and orient as optional?

        #   - Trim to the data region.  This trims the image, rn2img, proc_var,
        #     var, and datasec_img.
        if self.par['trim']:
            self.trim()

        #   - Re-orient to PypeIt convention. This re-orients the image, rn2img,
        #     proc_var, var, and datasec_img.
        if self.par['orient']:
            self.orient()

        #   - Check the shape of the bpm
        if self.bpm.shape != self.image.shape:

            # TODO: The logic of whether or not the BPM uses msbias to identify
            # bad pixels is difficult to follow.  Where and how the bpm is
            # created, and whether or not it uses msbias should be more clear.

            # The BPM is the wrong shape.  Assume this is because the
            # calibrations were taken with a different binning than the science
            # data, and assume this is because a BPM was provided as an
            # argument.  First erase the "protected" attribute, then access it
            # again using the @property method, which will recreated it based on
            # the expected shape for this frame.
            bpm_shape = self.bpm.shape                  # Save the current shape for the warning
            self._bpm = None                            # This erases the current bpm attribute
            if self.bpm.shape != self.image.shape:      # This recreates it
                # This should only happen because of a coding error, not a user error
                raise PypeItError(f'CODING ERROR: From-scratch BPM has incorrect shape!')
            # If the above was successful, the code can continue, but first warn
            # the user that the code ignored the provided bpm.
            fname_txt = ','.join([Path(f).name for f in self.filename]) if isinstance(self.filename, list) \
                        else Path(self.filename).name
            log.warning(f'Bad-pixel mask has incorrect shape: found {bpm_shape}, expected '
                      f'{self.image.shape}.  Assuming this is because different binning used for '
                      'various frames.  Recreating BPM specifically for this/these frame(s) '
                      f'({fname_txt}) and assuming the difference in the '
                      'binning will be handled later in the code.')

        #   - Include pixels with undefined raw values in the bad-pixel mask.
        #     NOTE: This creates a new array so that a BPM provided by the
        #     caller is not altered.
        if np.any(self.raw_undef):
            self._bpm = np.logical_or(self.bpm, self.raw_undef).astype(self.bpm.dtype)

        #   - Subtract processed bias
        if self.par['use_biasimage']:
            # Bias frame.  Shape and orientation must match *processed* image,.
            # Uncertainty from the bias subtraction is added to the variance.
            self.subtract_bias(bias)

        # TODO: Checking for count (well-depth) saturation should be done here.

        #   - Perform a non-linearity correction.  This is done before the
        #     flat-field and dark correction because the flat-field modifies
        #     the counts.
        if self.par['correct_nonlinear'] is not None:
            self.correct_nonlinear()

        #   - Create the dark current image(s).  The dark-current image *always*
        #     includes the tabulated dark current and the call below ensures
        #     that this is *always* subtracted from the image being processed,
        #     regardless of whether or not use_darkimage is true.  If a dark
        #     frame is provided and subtracted, its shape and orientation must
        #     match the *processed* image, and the units *must* be in
        #     electrons/counts.
        self.build_dark(dark_image=dark if self.par['use_darkimage'] else None,
                        expscale=self.par['dark_expscale'])

        #   - Subtract dark current.  This simply subtracts the dark current
        #     from the image being processed.  If available, uncertainty from
        #     the dark subtraction is added to the processing variance.
        self.subtract_dark()

        # Create the mosaic images.  This *must* come after trimming and
        # orienting and before determining the spatial flexure shift and
        # applying any flat-fielding.
        if self.nimg > 1 and mosaic:
            self.build_mosaic()

        # Calculate flexure, if slits are provided and the correction is
        # requested.  NOTE: This step must come after trim, orient (just like
        # bias and dark subtraction) and before field flattening.  Also the
        # function checks that the slits exist if running the spatial flexure
        # correction, so no need to do it again here.
        self.spat_flexure_shift = self.spatial_flexure_shift(slits, debug=debug) \
                                    if self.par['spat_flexure_correct'] else None

        #   - Subtract scattered light... this needs to be done before flatfielding.
        if self.par['subtract_scattlight']:
            self.subtract_scattlight(scattlight, slits)

        # Flat-field the data.  This propagates the flat-fielding corrections to
        # the variance.  The returned bpm is propagated to the PypeItImage
        # bitmask below.
        flat_bpm = self.flatfield(flatimages, slits=slits, debug=debug) if self.use_flat else None

        # Calculate the inverse variance
        self.ivar = self.build_ivar()

        #   - Subtract continuum level
        if self.par['subtract_continuum']:
            # Calculate a simple smooth continuum image, and subtract this from the frame
            self.subtract_continuum()

        # Generate a PypeItImage.
        # NOTE: To reconstruct the variance model, you need base_var, image,
        # img_scale, noise_floor, and shot_noise.
        _det, _image, _ivar, _datasec_img, _det_img, _rn2img, _base_var, _img_scale, _bpm, _ \
                = self._squeeze()
        # NOTE: BPM MUST BE A BOOLEAN!
        pypeitImage = pypeitimage.PypeItImage(_image, ivar=_ivar, amp_img=_datasec_img,
                                              det_img=_det_img, rn2img=_rn2img, base_var=_base_var,
                                              img_scale=_img_scale, detector=_det,
                                              spat_flexure=self.spat_flexure_shift,
                                              PYP_SPEC=self.spectrograph.name,
                                              units='e-' if self.par['apply_gain'] else 'ADU',
                                              exptime=self.exptime,
                                              noise_floor=self.par['noise_floor'],
                                              shot_noise=self.par['shot_noise'],
                                              bpm=_bpm.astype(bool), 
                                              filename=','.join(self.filename) if isinstance(self.filename, list) else self.filename)

        pypeitImage.rawheadlist = self.headarr
        pypeitImage.process_steps = [key for key in self.steps.keys() if self.steps[key]]

        # Mask(s)
        if self.par['mask_cr']:
            # TODO: CR rejection of the darks was failing for HIRES for some reason...
            pypeitImage.build_crmask(self.par)

        pypeitImage.build_mask(saturation='default', mincounts='default')
        # Flag pixels with undefined raw values (these are also included in the
        # BPM; see above)
        pypeitImage.update_mask(
            'IS_NAN', indx=self.raw_undef[0] if self.nimg == 1 else self.raw_undef
        )
        if flat_bpm is not None:
            pypeitImage.update_mask('BADSCALE', indx=flat_bpm)

        # Return
        return pypeitImage

    def _squeeze(self):
        """
        Convenience method for preparing attributes for construction of a
        :class:`~pypeit.images.pypeitimage.PypeItImage`.
        
        The issue is that :class:`~pypeit.images.rawimage.RawImage` image arrays
        are *always* 3D, even if there's only one image.  This is acceptable
        because use of :class:`~pypeit.images.rawimage.RawImage` is relatively
        self-contained.  It's really a namespace used for the image processing
        that disappears as soon as the image processing is done.

        :class:`~pypeit.images.pypeitimage.PypeItImage`, on the other hand, is a
        core class that is shared by many subclasses and used throughout the
        code base, meaning that it doesn't make sense to keep single images in
        3D arrays.

        This method "squeezes" (see `numpy.squeeze`_) the arrays used to
        construct a :class:`~pypeit.images.pypeitimage.PypeItImage` so that they
        are 3D only if they have to be.

        Returns:
            :obj:`tuple`: Returns the
            :class:`pypeit.images.detector_container.DetectorContainer` or
            :class:`pypeit.images.mosaic.Mosaic` instance, and the reshaped
            arrays with the image flux, inverse variance, amplifier number,
            detector number, readnoise-squared image, base-level variance, image
            scaling factor, and bad-pixel mask.
        """
        _det = self.detector[0] if self.mosaic is None else self.mosaic
        if self.nimg == 1:
            return _det, self.image[0], \
                   None if self.ivar is None else self.ivar[0], \
                   None if self.datasec_img is None else self.datasec_img[0], \
                   None if self.det_img is None else self.det_img[0], \
                   None if self.rn2img is None else self.rn2img[0], \
                   None if self.base_var is None else self.base_var[0], \
                   None if self.img_scale is None else self.img_scale[0], \
                   None if self.bpm is None else self.bpm[0], \
                   None if self.dq is None else self.dq[0]
        return _det, self.image, self.ivar, self.datasec_img, self.det_img, self.rn2img, \
                self.base_var, self.img_scale, self.bpm, self.dq

    def spatial_flexure_shift(self, slits, force=False, debug=False):
        """
        Calculate a spatial shift in the edge traces due to flexure.

        This is a simple wrapper for
        :func:`~pypeit.core.flexure.spat_flexure_shift`.

        Args:
            slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
                Slit edge traces
            force (:obj:`bool`, optional):
                Force the image to be field flattened, even if the step log
                (:attr:`steps`) indicates that it already has been.
            debug (:obj:`bool`, optional):
                Run in debug mode.

        Return:
            float: The calculated flexure correction

        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already field flattened
            log.warning('Spatial flexure shift already calculated.')
            return
        if self.nimg > 1:
            raise PypeItError('CODING ERROR: Must use a single image (single detector or detector '
                       'mosaic) to determine spatial flexure.')

        # get filename for QA.  self.filename is a list when a mosaic is built
        # from several files (e.g., JWST/NIRSpec); use the first one.
        _filename = self.filename[0] if isinstance(self.filename, (list, tuple)) \
                        else self.filename
        root = outputfiles.strip_raw_extension(_filename, self.spectrograph.allowed_extensions)
        basename = f'{root}_{self.spectrograph.get_det_name(self.det)}'
        outdir = str(Path(slits.calib_dir).parent) if slits.calib_dir is not None else None
        qa_outfile = qa.set_qa_filename(basename, 'spat_flexure_qa_corr', out_dir=outdir)

        self.spat_flexure_shift = flexure.spat_flexure_shift(self.image[0], slits, bpm=self._bpm[0],
                                                             maxlag=self.par['spat_flexure_maxlag'],
                                                             sigdetect=self.par['spat_flexure_sigdetect'],
                                                             debug=debug)

        # 2D plot
        if (debug):
            # Display QA as a debug plot
            qa.spat_flexure_qa(self.image[0], slits, self.spat_flexure_shift, gpm=np.logical_not(self._bpm[0]), vrange=self.par['spat_flexure_vrange'])

        if qa_outfile is not None:
            # Generate the QA plot
            log.info("Generating QA plot for spatial flexure")
            qa.spat_flexure_qa(self.image[0], slits, self.spat_flexure_shift, gpm=np.logical_not(self._bpm[0]), vrange=self.par['spat_flexure_vrange'], outfile=qa_outfile)


        self.steps[step] = True
        # Return
        return self.spat_flexure_shift

    def flatfield(self, flatimages, slits=None, force=False, debug=False):
        """
        Field flatten the processed image.

        This method uses the results of the flat-field modeling code (see
        :class:`~pypeit.flatfield.FlatField`) and any measured spatial shift due
        to flexure to construct slit-illumination, spectral response, and
        pixel-to-pixel response corrections, and multiplicatively removes them
        from the current image.  If available, the calculation is propagated to
        the variance image; however, no uncertainty in the flat-field
        corrections are included.

        .. warning::

            If you want the spatial flexure to be accounted for, you must first
            calculate the shift using
            :func:`~pypeit.images.rawimage.RawImage.spatial_flexure_shift`.

        Args:
            flatimages (:class:`~pypeit.flatfield.FlatImages`):
                Flat-field images used to apply flat-field corrections.
            slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
                Used to construct the slit illumination profile, and only 
                required if this is to be calculated and normalized out.  See
                :func:`~pypeit.flatfield.FlatImages.fit2illumflat`.
            force (:obj:`bool`, optional):
                Force the image to be field flattened, even if the step log
                (:attr:`steps`) indicates that it already has been.
            debug (:obj:`bool`, optional):
                Run in debug mode.

        Returns:
            `numpy.ndarray`_: Returns a boolean array flagging pixels were the
            total applied flat-field value (i.e., the combination if the
            pixelflat and illumination corrections) was <=0.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already field flattened
            log.warning('Image was already flat fielded.')
            return

        # Check input
        if flatimages.pixelflat_norm is None:
            # We cannot do any flat-field correction without a pixel flat (yet)
            raise PypeItError("Flat fielding desired but not generated/provided.")
        if self.par['use_illumflat'] and slits is None:
            raise PypeItError('Need to provide slits to create illumination flat.')
        if self.par['use_specillum'] and flatimages.pixelflat_spec_illum is None:
            raise PypeItError("Spectral illumination correction desired but not generated/provided.")
        if self.nimg > 1:
            raise PypeItError('CODING ERROR: Can only apply flat field to a single image (single '
                       'detector or detector mosaic).')

        # Generate the illumination flat, as needed
        illum_flat = 1.0
        if self.par['use_illumflat']:
            # TODO :: We don't have tilts here yet... might be ever so slightly better, especially on very tilted slits
            illum_flat = flatimages.fit2illumflat(slits, spat_flexure=self.spat_flexure_shift, finecorr=False)
            illum_flat *= flatimages.fit2illumflat(slits, spat_flexure=self.spat_flexure_shift, finecorr=True)
            if debug:
                left, right = slits.select_edges(flexure=self.spat_flexure_shift)
                viewer, ch = display.show_image(illum_flat, chname='illum_flat')
                display.show_slits(viewer, ch, left, right)  # , slits.id)
                #
                viewer, ch = display.show_image(self.image[0], chname='orig_image')
                display.show_slits(viewer, ch, left, right)  # , slits.id)

        # Retrieve the relative spectral illumination profile
        spec_illum = flatimages.pixelflat_spec_illum if self.par['use_specillum'] else 1.

        # Apply flat-field correction
        # NOTE: Using flat.flatfield to effectively multiply image*img_scale is
        # a bit overkill...
        total_flat = flatimages.pixelflat_norm * illum_flat * spec_illum
        self.img_scale = np.expand_dims(utils.inverse(total_flat), 0)
        self.image[0], flat_bpm = flat.flatfield(self.image[0], total_flat)
        self.steps[step] = True
        return flat_bpm

    def orient(self, force=False):
        """
        Orient image attributes such that they follow the ``PypeIt`` convention
        with spectra running blue (down) to red (up) and with orders decreasing
        from high (left) to low (right).
        
        This edits :attr:`image`, :attr:`rn2img` (if it exists),
        :attr:`proc_var` (if it exists), :attr:`datasec_img`, and
        :attr:`raw_undef` in place.

        Args:
            force (:obj:`bool`, optional):
                Force the image to be re-oriented, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        # Check if already oriented
        if self.steps[step] and not force:
            log.warning('Image was already oriented.')
            return
        # Orient the image to have blue/red run bottom to top
        self.image = np.array([self.spectrograph.orient_image(d, i) 
                               for d,i in zip(self.detector, self.image)])
        if self.rn2img is not None:
            self.rn2img = np.array([self.spectrograph.orient_image(d, i)
                                    for d,i in zip(self.detector, self.rn2img)])
        if self.dq is not None:
            self.dq = np.array([self.spectrograph.orient_image(d, i)
                                for d,i in zip(self.detector, self.dq)])
        if self.proc_var is not None:
            self.proc_var = np.array([self.spectrograph.orient_image(d, i)
                                      for d,i in zip(self.detector, self.proc_var)])
        self.datasec_img = np.array([self.spectrograph.orient_image(d, i)
                                     for d,i in zip(self.detector, self.datasec_img)])
        self.raw_undef = np.array([
            self.spectrograph.orient_image(d, i) for d,i in zip(self.detector, self.raw_undef)
        ])
        self.steps[step] = True

    def subtract_bias(self, bias_image, force=False):
        """
        Subtract a bias image.
        
        If the ``bias_image`` object includes an inverse variance image and if
        :attr:`var` is available, the error in the bias is propagated to the
        bias-subtracted image.

        Args:
            bias_image (:class:`~pypeit.images.pypeitimage.PypeItImage`):
                Bias image
            force (:obj:`bool`, optional):
                Force the image to be subtracted, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already bias subtracted
            log.warning('Image was already bias subtracted.')
            return
        _bias = bias_image.image if self.nimg > 1 else np.expand_dims(bias_image.image, 0)
        if self.image.shape != _bias.shape:
            raise PypeItError('Shape mismatch with bias image!')
        self.image -= _bias
        # TODO: Also incorporate the mask?
        if bias_image.ivar is not None and self.proc_var is not None:
            self.proc_var += utils.inverse(bias_image.ivar if self.nimg > 1 
                                           else np.expand_dims(bias_image.ivar, 0))
        self.steps[step] = True

    # TODO: expscale is currently not a parameter that the user can control.
    # Should it be?
    def build_dark(self, dark_image=None, expscale=False):
        """
        Build the dark image data used for dark subtraction and error
        propagation.

        If a dark image is not provided, the dark image is simply the tabulated
        value and the error is set to None.  Otherwise, the dark is the
        combination of the tabulated dark-current for the detector and a dark
        image.  For this to be appropriate, the dark image (if provided) *must*
        also have had the tabulated dark-current value subtracted from it.

        Also, the processing of the dark image (if provided) should match the
        processing of the image being processed.  For example, if this image has
        been bias subtracted, so should be the dark image.

        If the ``dark_image`` object includes an inverse variance estimate, this
        is used to set the dark-current error.

        .. warning::

            Typically dark frames should have the same exposure time as the
            image being processed.  However, beware if that's not the case, and 
            make sure any use of exposure time scaling of the counts (see
            ``expscale``) is appropriate!

        Args:
            dark_image (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                The *observed* dark image in counts (not counts/s).  If None,
                only the tabulated dark-current are used to construct the dark
                image(s).
            expscale (:obj:`bool`, optional):
                Scale the dark image (if provided) by the ratio of the exposure
                times so that the counts per second represented by the dark
                image are correct.
        """
        # TODO: Is the dark-current amplifier dependent?  Also, this usage means
        # that darkcurr cannot be None.

        # Tabulated dark current is in e-/pixel/hour and exptime is in s, the
        # 3600 factor converts the dark current to e-/pixel, and the
        # multiplication by the number of binned pixels converts to e- (per
        # binned pixel).  The dark counts per binned pixel is determined
        # separately for each detector.
        self.dark = np.array([np.prod(parse.parse_binning(d.binning))*d.darkcurr
                                * self.exptime / 3600. for d in self.detector])

        if dark_image is None:
            # Reformat the tabulated dark counts into an image for each
            # detector.
            self.dark = np.repeat(self.dark, np.prod(self.image.shape[1:])
                                  ).reshape(self.image.shape)
            return

        # Include the deviations from the tabulated value as determined by an
        # observed dark image.
        _dark = dark_image.image if self.nimg > 1 else np.expand_dims(dark_image.image, 0)
        if self.image.shape != _dark.shape:
            # Shapes must match
            raise PypeItError(f'Dark image shape mismatch; expected {self.image.shape}, '
                       f'found {_dark.shape}.')

        # Scale the observed dark counts by the ratio of the exposure times.
        # TODO: Include a warning when the scaling is "significant"?
        scale = self.exptime / dark_image.exptime if expscale else 1.

        # Warn the user if the counts in the dark image are significantly
        # different from the tabulated value.  The 50% difference is not
        # well justified but, for now, hard-coded.
        med_dark = np.median(scale * _dark, axis=(1,2))
        large_signal = np.absolute(med_dark) > 0.5*self.dark
        if any(large_signal):
            med_str = np.array2string(med_dark, formatter={'float_kind':lambda x: "%.2f" % x},
                                      separator=',')
            drk_str = np.array2string(0.5*self.dark, formatter={'float_kind':lambda x: "%.2f" % x},
                                      separator=',')
            log.warning(f'Dark-subtracted dark frame has significant signal remaining.  Median '
                        f'counts are {med_str}; warning threshold = +/- {drk_str}.')

        # Combine the tabulated and observed dark values
        # NOTE: This converts self.dark from a vector to an array
        self.dark = scale * _dark + self.dark[:,None,None]
        if dark_image.ivar is not None:
            _dark_ivar = dark_image.ivar if self.nimg > 1 else np.expand_dims(dark_image.ivar, 0)
            # Include the scaling in the error, if available
            self.dark_var = scale**2 * utils.inverse(_dark_ivar)

    def subtract_dark(self, force=False):
        """
        Subtract detector dark current.

        The :attr:`dark` and :attr:`dark_ivar` arrays must have already been
        constructed using :func:`build_dark`.  If they aren't, a warning is
        thrown and nothing is done.

        Args:
            force (:obj:`bool`, optional):
                Force the dark to be subtracted, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already bias subtracted
            log.warning('Image was already dark subtracted.')
            return

        if self.dark is None:
            raise PypeItError('Dark image has not been created!  Run build_dark.')

        self.image -= self.dark
        if self.dark_var is not None:
            # Include the variance in the dark image
            self.proc_var += self.dark_var
        self.steps[step] = True

    def subtract_overscan(self, force=False):
        """
        Analyze and subtract the overscan from the image

        If this is a mosaic, loop over the individual detectors

        Args:
            force (:obj:`bool`, optional):
                Force the image to be overscan subtracted, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already overscan subtracted
            log.warning("Image was already overscan subtracted!")
            return

        # NOTE: procimg.subtract_overscan checks that the provided images all
        # have the same shape.  This will fault if the images have already been
        # trimmed.
        _os_img = [None]*self.nimg
        var = [None]*self.nimg
        for i in range(self.nimg):
            # Subtract the overscan.  var is the variance in the overscan
            # subtraction.
            _os_img[i], var[i] = procimg.subtract_overscan(
                self.image[i], self.datasec_img[i], self.oscansec_img[i],
                method=self.par['overscan_method'], params=self.par['overscan_par'],
                var=None if self.rn2img is None else self.rn2img[i], bpm=self.raw_undef[i]
            )
        self.image = np.array(_os_img)
        # Parse the returned value
        if self.rn2img is not None:
            # Include the variance in the overscan subtraction in the
            # "processing variance"
            self.proc_var += np.array(var)
        self.steps[step] = True

    def subtract_pattern(self):
        """
        Analyze and subtract the pattern noise from the image.

        This is primarily a wrapper for
        :func:`~pypeit.core.procimg.subtract_pattern`.

        """
        step = inspect.stack()[0][3]
        if self.steps[step]:
            # Already pattern subtracted
            log.warning("Image was already pattern subtracted!")
            return

        # The image cannot have already been trimmed
        if self.oscansec_img.shape != self.image.shape:
            raise PypeItError('Must estimate readnoise before trimming the image.')

        # Calculate the slit image
        _ps_img = [None]*self.nimg
        for i in range(self.nimg):
            # The image must have an overscan region for this to work.
            if not np.any(self.oscansec_img[i] > 0):
                raise PypeItError('Image has no overscan region.  Pattern noise cannot be subtracted.')

            patt_freqs = self.spectrograph.calc_pattern_freq(self.image[i], self.datasec_img[i],
                                                             self.oscansec_img[i], self.hdu)
            # Final check to make sure the list isn't empty (which it shouldn't be, anyway)
            if len(patt_freqs) == 0:
                patt_freqs = None
            # Subtract the pattern and overwrite the current image
            _ps_img[i] = procimg.subtract_pattern(self.image[i], self.datasec_img[i],
                                                  self.oscansec_img[i], frequency=patt_freqs)
        self.image = np.array(_ps_img)
        self.steps[step] = True

    def subtract_continuum(self, force=False):
        """
        Subtract the continuum level from the image.

        Args:
            force (:obj:`bool`, optional):
                Force the continuum to be subtracted, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already bias subtracted
            log.warning('Image was already continuum subtracted.')
            return

        # Generate the continuum image
        for ii in range(self.nimg):
            cont = np.zeros((self.image.shape[1], self.image.shape[2]))
            for rr in range(self.image.shape[2]):
                cont_now, cont_mask = arc.iter_continuum(self.image[ii, :, rr])
                cont[:,rr] = cont_now
            self.image[ii,:,:] -= cont
        #cont = ndimage.median_filter(self.image, size=(1,101,3), mode='reflect')
        self.steps[step] = True

    @staticmethod
    def _scattlight_modpar(modpar):
        """
        Return a copy of a scattered-light parameter vector with the zero-level
        removed.

        Element 8 holds the constant flux offset (the "zero-level") of the
        scattered-light model.  The zero-level is determined separately by the
        fine-correction step, so it is set to zero here before the model is
        evaluated.

        Parameters
        ----------
        modpar : `numpy.ndarray`_
            Scattered-light model parameters (e.g. from a calibration frame or
            the spectrograph archive).

        Returns
        -------
        `numpy.ndarray`_
            A copy of ``modpar`` with element 8 set to 0.
        """
        _modpar = modpar.copy()
        _modpar[8] = 0.0
        return _modpar

    def subtract_scattlight(self, msscattlight, slits, debug=False):
        """
        Analyze and subtract the scattered light from the image.

        This is primarily a wrapper for
        :func:`~pypeit.core.scattered_light_model`.

        Parameters
        ----------
        msscattlight : :class:`~pypeit.scattlight.ScatteredLight`
            Scattered light calibration frame
        slits : :class:`~pypeit.slittrace.SlitTraceSet`
            Slit edge information
        debug : :obj:`bool`, optional
            If True, debug the computed scattered light image
        """
        step = inspect.stack()[0][3]
        if self.steps[step]:
            # Already pattern subtracted
            log.warning("The scattered light has already been subtracted from the image!")
            return

        if self.par["scattlight"]["method"] == "model" and (msscattlight is None or msscattlight.scattlight_param is None):
            log.warning("Scattered light parameters are not set. Cannot perform scattered light subtraction.")
            return

        # Obtain some information that is needed for the scattered light
        binning = self.detector[0]['binning']
        dispname = self.spectrograph.get_meta_value(self.spectrograph.get_headarr(self.filename), 'dispname')

        # Loop over the images
        var = utils.inverse(self.build_ivar())  # Build a temporary variance frame to be used for the CR mask
        spatbin = parse.parse_binning(self.detector[0]['binning'])[1]
        for ii in range(self.nimg):
            # Mask pixels affected by CR
            crmask = procimg.lacosmic(self.image[ii, ...],# saturation=saturation, nonlinear=nonlinear,
                                      bpm=self.bpm[ii, ...], varframe=var[ii, ...], maxiter=self.par['lamaxiter'],
                                      grow=self.par['grow'], remove_compact_obj=self.par['rmcompact'],
                                      sigclip=self.par['sigclip'], sigfrac=self.par['sigfrac'],
                                      objlim=self.par['objlim'])
            # Replace all bad pixels with the nearest good pixel
            full_bpm = self.bpm[ii, ...] | crmask
            _img = utils.replace_bad(self.image[ii, ...], full_bpm)
            # Apply the requested method for the scattered light
            do_finecorr = self.par["scattlight"]["finecorr_method"] is not None
            if self.par["scattlight"]["method"] == "model":
                # Use the best-fitting model parameters from the calibration frame
                scatt_img = scattlight.scattered_light_model_pad(
                    self._scattlight_modpar(msscattlight.scattlight_param), _img)
                if debug:
                    specbin, spatbin = parse.parse_binning(self.detector[0]['binning'])
                    tmp = msscattlight.scattlight_param.copy()
                    # The following printout is the same format that is used in the spectrgraph files for archiving a good set
                    # of starting parameter values for future reductions. The following printout is only useful for developers
                    # that want to store a solution in a spectrograph file.
                    strprint = f"x0 = np.array([{tmp[0]*specbin} / specbin, {tmp[1]*spatbin} / spatbin,  # Gaussian kernel widths\n" + \
                               f"               {tmp[2]*specbin} / specbin, {tmp[3]*spatbin} / spatbin,  # Lorentzian kernel widths\n" + \
                               f"               {tmp[4]*specbin} / specbin, {tmp[5]*spatbin} / spatbin,  # pixel offsets\n" + \
                               f"               {tmp[6]}, {tmp[7]},  # Zoom factor (spec, spat)\n" + \
                               f"               {tmp[8]},  # constant flux offset\n" + \
                               f"               {tmp[9]},  # kernel angle\n" + \
                               f"               {tmp[10]},  # Relative kernel scale (>1 means the kernel is more Gaussian, >0 but <1 makes the profile more lorentzian)\n" + \
                               f"               {tmp[11]}, {tmp[12]},  # Polynomial terms (coefficients of \"spat\" and \"spat*spec\")\n" + \
                               f"               {tmp[13]}, {tmp[14]}, {tmp[15]}])  # Polynomial terms (coefficients of spec**index)\n"
                    print(strprint)
                    pad = msscattlight.pad // spatbin
                    offslitmask = slits.slit_img(pad=pad, flexure=None) == -1
                    from matplotlib import pyplot as plt
                    _frame = self.image[ii, ...]
                    vmin, vmax = 0, np.max(scatt_img)
                    plt.subplot(221)
                    plt.imshow(_frame, vmin=vmin, vmax=2*np.median(_frame))
                    plt.subplot(222)
                    plt.imshow(_frame*offslitmask, vmin=-2*vmax, vmax=2*vmax)
                    plt.subplot(223)
                    plt.imshow(scatt_img*offslitmask, vmin=-2*vmax, vmax=2*vmax)
                    plt.subplot(224)
                    plt.imshow((_frame - scatt_img)*offslitmask, vmin=-vmax/5, vmax=vmax/5)
                    # plt.imshow((_frame - scatt_img)*offslitmask, vmin=-vmax/5, vmax=vmax/5)
                    plt.show()
            elif self.par["scattlight"]["method"] == "archive":
                # Use archival model parameters
                arx_modpar, _ = self.spectrograph.scattered_light_archive(binning, dispname)
                if arx_modpar is None:
                    raise PypeItError(f"{self.spectrograph.name} does not have archival scattered light parameters. Please "
                               f"set 'scattlight_method' to another option.")
                scatt_img = scattlight.scattered_light_model(self._scattlight_modpar(arx_modpar), _img)
            elif self.par["scattlight"]["method"] == "frame":
                # Calculate a model specific for this frame.
                # Use pad from the scattlight calibration if available,
                # otherwise fall back to finecorr_pad.
                _pad = msscattlight.pad if msscattlight is not None \
                    else self.par['scattlight']['finecorr_pad']
                pad = _pad // spatbin
                offslitmask = slits.slit_img(pad=pad, flexure=None) == -1
                # Get starting parameters for the scattered light model
                x0, bounds = self.spectrograph.scattered_light_archive(binning, dispname)
                # Perform a fit to the scattered light
                scatt_img, _, success = scattlight.scattered_light(self.image[ii, ...], full_bpm, offslitmask,
                                                                   x0, bounds)
                # If failure, revert back to predefined model parameters: prefer
                # the scattered-light calibration frame, else the archive.
                if not success:
                    if msscattlight is not None:
                        log.warning("Scattered light model failed - using predefined model parameters")
                        fallback_modpar = msscattlight.scattlight_param
                    else:
                        log.warning("Scattered light model failed - using archival model parameters")
                        fallback_modpar, _ = self.spectrograph.scattered_light_archive(binning, dispname)
                    scatt_img = scattlight.scattered_light_model(
                        self._scattlight_modpar(fallback_modpar), _img)
            elif self.par["scattlight"]["method"] == "gaps":
                # Measure scattered light in inter-slit gaps and interpolate.
                # Requires spectrograph to implement subtract_scattered_light_gaps().
                offslitmask = slits.slit_img(flexure=None) == -1
                scatt_img = self.spectrograph.subtract_scattered_light_gaps(
                    self.image[ii, ...], offslitmask)
            else:
                log.warning("Scattered light not performed")
                scatt_img = np.zeros(self.image[ii, ...].shape)
                do_finecorr = False
            # Check if a fine correction to the scattered light should be applied
            if do_finecorr:
                pad = self.par['scattlight']['finecorr_pad'] // spatbin
                offslitmask = slits.slit_img(pad=pad, flexure=None) == -1
                # Check if the user wishes to mask some inter-slit regions
                if self.par['scattlight']['finecorr_mask'] is not None:
                    # Get the central trace of each slit
                    left, right, _ = slits.select_edges(flexure=None)
                    centrace = 0.5*(left+right)
                    # Now mask user-defined inter-slit regions
                    offslitmask = scattlight.mask_slit_regions(offslitmask, centrace,
                                                               mask_regions=self.par['scattlight']['finecorr_mask'])
                # Calculate the fine correction to the scattered light image, and add it to the full model
                scatt_img += scattlight.fine_correction(_img-scatt_img, full_bpm, offslitmask,
                                                        method=self.par['scattlight']['finecorr_method'],
                                                        polyord=self.par['scattlight']['finecorr_order'])
            # Subtract the total scattered light model from the image
            self.image[ii, ...] -= scatt_img
        self.steps[step] = True

    def trim(self, force=False):
        """
        Trim image attributes to include only the science data.
        
        This edits :attr:`image`, :attr:`rn2img` (if it exists),
        :attr:`proc_var` (if it exists), :attr:`datasec_img`, and
        :attr:`raw_undef` in place.

        Args:
            force (:obj:`bool`, optional):
                Force the image to be trimmed, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.rawimage.shape is not None and self.image.shape != self.rawimage.shape:
            # Image *must* have been trimmed already because shape does not
            # match raw image
            self.steps[step] = True
            log.warning('Image shape does not match raw image.  Assuming it was already trimmed.')
            return
        if self.steps[step] and not force:
            # Already trimmed
            log.warning('Image was already trimmed.')
            return
        self.image = np.array([procimg.trim_frame(i, d < 1)
                               for i, d in zip(self.image, self.datasec_img)])
        if self.rn2img is not None:
            self.rn2img = np.array([procimg.trim_frame(r, d < 1)
                                    for r, d in zip(self.rn2img, self.datasec_img)])
        if self.dq is not None:
            self.dq = np.array([procimg.trim_frame(dq, d < 1)
                                for dq, d in zip(self.dq, self.datasec_img)])
        if self.proc_var is not None:
            self.proc_var = np.array([procimg.trim_frame(p, d < 1)
                                      for p, d in zip(self.proc_var, self.datasec_img)])
        self.raw_undef = np.array([
            procimg.trim_frame(u, d < 1) for u, d in zip(self.raw_undef, self.datasec_img)
        ])
        # NOTE: This must be done last because the untrimmed image is used for
        # deciding what to trim!
        self.datasec_img = np.array([procimg.trim_frame(d, d < 1) for d in self.datasec_img])
        self.steps[step] = True

    def build_mosaic(self):
        """
        When processing multiple detectors, this remaps the detector data to a mosaic.

        This is largely a wrapper for multiple calls to
        :func:`~pypeit.core.mosaic.build_image_mosaic`.  Resampling is currently
        restricted to nearest grid-point interpolation (``order=0``).

        Construction of the mosaic(s) must be done *after* the images have been
        trimmed and oriented to follow the ``PypeIt`` convention.

        This function remaps ``image``, ``datasec_img``, ``raw_undef``,
        ``rn2img``, ``dark``, ``dark_var``, ``proc_var``, and ``base_var``.
        These are all originally calculated in the native detector frame.
        Because ``img_scale`` is only related to the flat-field images, it is
        not remapped because these images are always processed in the mosaic
        frame.
        """
        if self.nimg == 1:
            # NOTE: This also catches cases where the mosaicing has already been
            # performed.
            log.warning('There is only one image, so there is nothing to mosaic!')
            return

        # Check that the mosaicing is allowed
        if not self.steps['trim'] or not self.steps['orient']:
            raise PypeItError('Images must be trimmed and PypeIt-oriented before mosaicing.')

        # Create images that will track which detector contributes to each pixel
        # in the mosaic.  These images are created here first *before*
        # `self.image` is mosaiced below. NOTE: This assumes there is no overlap
        # in the detector mosaic (which should be true).
        self.det_img = np.array([np.full(img.shape, d.det, dtype=int)
                                    for img,d in zip(self.image, self.detector)])

        # Transform the image data to the mosaic frame.  This call determines
        # the shape of the mosaic image and adjusts the relative transforms to
        # the absolute mosaic frame.
        self.image, _, _img_npix, _tforms = build_image_mosaic(self.image, self.mosaic.tform, order=self.mosaic.msc_ord)
        shape = self.image.shape
        # Maintain dimensionality
        self.image = np.expand_dims(self.image, 0)

        # For the remaining transforms, we can use the first call to skip over
        # the need to determine the output mosaic shape and the adjusted
        # transforms.

        # Transform the BPM and maintain its type
        bpm_type = self.bpm.dtype
        self._bpm = build_image_mosaic(self.bpm.astype(float), _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
        # Include pixels that have no contribution from the original image in
        # the bad pixel mask of the mosaic.
        self._bpm[_img_npix < 1] = 1
        # np.round helps to deal with cases where the interpolation is performed
        # and values of adjacent pixels are combined
        self._bpm = np.expand_dims(np.round(self._bpm).astype(bpm_type), 0)

        # NOTE: The bitmask is set by a combination of pixels without any
        # contributions when creating the image mosaic and when mosaicing the
        # detector bpms.  The `_img_npix` equivalent for the other mosaics
        # (e.g., the rn2img mosaic) should be identical.

        # Transform the mask of undefined raw pixels.  Pixels without any
        # contribution from the original images are flagged by the BPM, not
        # this mask.
        self.raw_undef, *_ = build_image_mosaic(
            self.raw_undef.astype(float), _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord
        )
        self.raw_undef[_img_npix < 1] = 0.
        self.raw_undef = np.expand_dims(np.round(self.raw_undef).astype(bool), 0)

        # Get the pixels associated with each amplifier
        self.datasec_img = build_image_mosaic(self.datasec_img.astype(float), _tforms,
                                              mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
        self.datasec_img = np.expand_dims(np.round(self.datasec_img).astype(int), 0)

        # Get the pixels associated with each detector
        self.det_img = build_image_mosaic(self.det_img.astype(float), _tforms,
                                          mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
        self.det_img = np.expand_dims(np.round(self.det_img).astype(int), 0)

        # Transform all the variance arrays, as necessary
        if self.rn2img is not None:
            self.rn2img = build_image_mosaic(self.rn2img, _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.rn2img = np.expand_dims(self.rn2img, 0)
        if self.dq is not None:
            self.dq = build_image_mosaic(self.dq.astype(float), _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.dq = np.expand_dims(np.round(self.dq).astype(int), 0)
        if self.dark is not None:
            self.dark = build_image_mosaic(self.dark, _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.dark = np.expand_dims(self.dark, 0)
        if self.dark_var is not None:
            self.dark_var = build_image_mosaic(self.dark_var, _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.dark_var = np.expand_dims(self.dark_var, 0)
        if self.proc_var is not None:
            self.proc_var = build_image_mosaic(self.proc_var, _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.proc_var = np.expand_dims(self.proc_var, 0)
        if self.base_var is not None:
            self.base_var = build_image_mosaic(self.base_var, _tforms, mosaic_shape=shape, order=self.mosaic.msc_ord)[0]
            self.base_var = np.expand_dims(self.base_var, 0)

        # TODO: Mosaicing means that many of the internals are no longer
        # valid/useful.  Specifically, I set ronoise, rawimage, rawdatsec_img,
        # and oscansec_img to None, which will force the code to barf if some of
        # the methods that use these are called after the mosaicing.
        self.ronoise = None
        self.rawimage = None
        self.rawdatasec_img = None
        self.oscansec_img = None
        self.nimg = 1
        self.steps[inspect.stack()[0][3]] = True

    def __repr__(self):
        fname=','.join(self.filename) if isinstance(self.filename, list) else self.filename
        return f'<{self.__class__.__name__}: file={fname}, nimg={self.nimg}, ' \
               f'steps={self.steps}>'


class NIRSpecRawImage(RawImage):
    """
    Subclass of :class:`RawImage` for JWST NIRSpec data.

    Overrides the variance-image construction, flat-fielding, trimming, and
    image-processing methods to match the JWST NIRSpec calibration workflow.
    Rather than estimating the readnoise from overscan regions (NIRSpec rate
    images have none), this class reads the pre-computed ``VAR_RNOISE``
    extension produced by the JWST pipeline and, if requested, adds the
    excess noise measured on the pixels without signal (see
    :func:`estimate_readnoise`).  As in the base class, the shot noise is
    computed from the image counts; the ``VAR_POISSON`` extension is not used
    because it also includes the shot noise of the (subtracted) dark current.
    Processing steps that are already handled upstream by the JWST pipeline
    (gain, overscan, bias, dark, scattered-light subtraction, spatial flexure)
    are skipped.

    The constructor signature is identical to :class:`RawImage`.  The NIRSpec-
    specific ``slit_slices`` argument is passed to :func:`process` rather than
    to the constructor.

    See :class:`RawImage` for constructor arguments and attributes.

    Additional attributes set during :func:`process`:
        slit_slices (:obj:`list`):
            List of ``(spat_start, spat_end, spec_start, spec_end)`` tuples
            (0-indexed, exclusive end) defining where the slit data lives in
            the full-detector pixel frame, one entry per detector.  Set by
            :func:`process` and consumed by :func:`trim`.
    """

    def electrons_per_rate(self, i):
        r"""
        Conversion from the count rate of the JWST products (DN/s) to the
        number of electrons over which the rate is measured, for one detector.

        The JWST ramp fit measures the rate of each integration between its
        first and last group, i.e., over :math:`(N_{\rm groups} - 1)\ t_{\rm
        group}`, and combines the :math:`N_{\rm ints}` integrations, so that
        the shot noise of the rate corresponds to the electrons collected
        over the total ramp time :math:`t_{\rm ramp} = (N_{\rm groups} - 1)\
        t_{\rm group}\ N_{\rm ints}`; e.g., the JWST ``VAR_POISSON`` array
        is the rate divided by the gain and :math:`t_{\rm ramp}`.  The ramp
        time is shorter than the effective exposure time, :attr:`exptime`
        (``EFFEXPTM`` = :math:`N_{\rm groups}\ t_{\rm group}\ N_{\rm
        ints}`).  The gain (e-/DN) is the median gain of the detector (see
        :func:`~pypeit.spectrographs.jwst_nirspec.JWSTNIRSpecSpectrograph.get_detector_par`).

        Args:
            i (:obj:`int`):
                Index of the detector in :attr:`detector`.

        Returns:
            :obj:`float`: The gain times the ramp time, in e- per DN/s.
        """
        hdr = self.headarr[0]
        t_ramp = (hdr['NGROUPS'] - 1) * hdr['TGROUP'] * hdr['NINTS']
        return float(np.atleast_1d(self.detector[i].gain)[0]) * t_ramp

    def counts_per_electron(self):
        """
        Conversion from electrons to the counts of the image (:attr:`image`,
        i.e., the count rate times :attr:`exptime`) for each pixel.

        This is the count scaling of the image before the flat-field
        correction (see :attr:`img_scale` and :func:`electrons_per_rate`),
        such that the image divided by the count scaling is the number of
        detected electrons, as expected by the noise model (see
        :func:`~pypeit.core.procimg.variance_model`).  For a mosaic, the
        conversion of each pixel is that of its detector (see
        :attr:`det_img`); the gaps between the detectors, which have no data,
        get a conversion of 1.

        Returns:
            `numpy.ndarray`_: Conversion for each pixel, with the same shape
            as :attr:`image` (a 1-D object array of 2-D arrays if the
            detectors have different shapes).
        """
        scale = {d.det: self.exptime / self.electrons_per_rate(i)
                 for i, d in enumerate(self.detector)}
        if self.det_img is not None:
            out = np.ones(self.image.shape, dtype=float)
            for det, s in scale.items():
                out[self.det_img == det] = s
            return out
        out = [np.full(np.shape(img), scale[d.det], dtype=float)
               for img, d in zip(self.image, self.detector)]
        if len(set(o.shape for o in out)) == 1:
            return np.array(out)
        _out = np.empty(self.nimg, dtype=object)
        for i in range(self.nimg):
            _out[i] = out[i]
        return _out

    def build_rn2img(self, units='e-', digitization=False):
        """
        Build the readnoise variance image from the JWST pipeline output.

        Instead of estimating readnoise from overscan regions (as in
        :class:`RawImage`), this reads the pre-computed ``VAR_RNOISE``
        extension from the calibration FITS file, in (DN/s)², and converts it
        to electrons² (the units of the readnoise variance in the noise
        model) by multiplying it by the square of the gain times the ramp
        time (see :func:`electrons_per_rate`).

        The ``units`` and ``digitization`` arguments are accepted for
        interface compatibility but are not used.

        Args:
            units (:obj:`str`, optional):
                Ignored; present for interface compatibility with the base class.
            digitization (:obj:`bool`, optional):
                Ignored; present for interface compatibility with the base class.

        Returns:
            `numpy.ndarray`_: Readnoise variance image.  Shape is
            ``(nimg, nspec, nspat)`` when all detectors have the same pixel
            dimensions; a 1-D object array of length ``nimg`` whose elements
            are 2-D arrays when the detectors differ in size (e.g. a mosaic
            reduction where NRS1 and NRS2 have different slit extents).
        """

        # NOTE: We don't use the tabulated self.ronoise, but the already available ronoise image from jwst output

        _, var_ronoise,_, _, _, _ = self.spectrograph.get_rawimage(self.filename, self.det, keys='VAR_RNOISE')
        if self.nimg == 1:
            var_ronoise = np.expand_dims(var_ronoise, 0)

        rn2 = [None]*self.nimg
        for i in range(self.nimg):
            # Compute and return the readnoise variance image
            rn2[i] = var_ronoise[i] * self.electrons_per_rate(i)**2

        # Return uniform 3-D array when all shapes match, else 1-D object array.
        shapes = [r.shape for r in rn2]
        if len(set(shapes)) == 1:
            return np.array(rn2)
        out = np.empty(self.nimg, dtype=object)
        for i in range(self.nimg):
            out[i] = rn2[i]
        return out

    def estimate_readnoise(self):
        r"""
        Add the detector noise missing from ``VAR_RNOISE`` to the readnoise
        variance image (:attr:`rn2img`).

        The ``VAR_RNOISE`` array produced by the JWST ramp fit underestimates
        the noise of the pixels without signal, mostly because of the detector
        noise that accumulates along the ramp (a random walk that includes the
        shot noise of the dark current; the JWST pipeline includes the latter
        in ``VAR_POISSON``, which is not used by PypeIt).  NIRSpec rate images
        have no overscan region (the reference pixels are flagged as
        ``DO_NOT_USE`` and have no data), so, unlike the base class, the noise
        is measured on the pixels that receive no light (e.g., between the
        slits).  For each detector, a constant excess variance is added to
        :attr:`rn2img`:

            - If the PypeIt file lists other exposures with the same
              configuration (e.g., the exposures of a nod sequence), the
              excess readnoise is measured on the differences of these
              exposures (see
              :func:`~pypeit.spectrographs.jwst_nirspec.JWSTNIRSpecSpectrograph.get_rn_excess`).
              This is the preferred measurement, because faint fixed
              structure in the pixels without signal (e.g., light leaking
              through the closed MSA shutters) cancels in the differences.

            - Otherwise, the excess is measured on the pixels without signal
              of this full-frame image, i.e., the pixels not flagged as
              ``DO_NOT_USE``, at least 16 pixels from the detector edges, and
              with an absolute count rate, smoothed with a 15x15 boxcar, below
              0.003 DN/s (see :func:`~pypeit.core.procimg.signal_free_pixels`):
              it is the constant variance needed for the robust standard
              deviation of the pixel values, divided by the square root of the
              readnoise variance plus the excess, to be unity (see
              :func:`~pypeit.core.procimg.excess_variance`).  This
              overestimates the noise if the pixels without signal contain
              faint fixed structure.  If too few pixels without signal are
              found (e.g., if the image is the cutout of a single slit), the
              readnoise variance is not changed.

        This must be called after :func:`build_rn2img` and before
        :func:`trim`.

        .. warning::

            This function edits :attr:`rn2img` in place.
        """
        if self.steps['trim']:
            raise PypeItError('Must estimate readnoise before trimming the image.')
        if self.rn2img is None:
            raise PypeItError('Must build the readnoise variance image before estimating the '
                              'readnoise.')
        for i in range(self.nimg):
            # The readnoise variance is in electrons^2; see build_rn2img
            e_per_rate = self.electrons_per_rate(i)
            rn2img = self.rn2img[i]
            gpm = rn2img > 0
            # NOTE: rn2img can be a view of self.rn2img, so the median must be
            # computed before self.rn2img is updated.
            rn_median = np.sqrt(np.median(rn2img[gpm])) / e_per_rate
            rn_excess = self.spectrograph.get_rn_excess(self._detector_file(i))
            if rn_excess is None:
                excess = self._measure_excess_variance(i)
                if excess is None:
                    continue
                source = 'measured on this exposure'
            else:
                excess = (rn_excess * e_per_rate)**2
                source = 'measured on the exposure differences'
            self.rn2img[i] = np.where(gpm, rn2img + excess, rn2img)
            log.info(f'{self.detector[i].name}: adding an excess readnoise of '
                     f'{np.sqrt(excess)/e_per_rate:.3g} DN/s ({source}) to VAR_RNOISE (median '
                     f'noise {rn_median:.3g} DN/s).')

    def _detector_file(self, i):
        """
        Return the file with the data of a detector.

        Args:
            i (:obj:`int`):
                Index of the detector in :attr:`detector`.

        Returns:
            :obj:`str`: The file name.
        """
        files = self.filename if isinstance(self.filename, list) else [self.filename]
        match = [f for f in files if f'nrs{self.detector[i].det}' in Path(f).name]
        if len(match) == 0:
            raise PypeItError(f'Could not find the file of detector nrs{self.detector[i].det} '
                              f'in {files}.')
        return match[0]

    def _measure_excess_variance(self, i, min_pixels=10000):
        """
        Measure the variance missing from :attr:`rn2img` on the pixels without
        signal of a single full-frame exposure; see :func:`estimate_readnoise`.

        Args:
            i (:obj:`int`):
                Index of the detector in :attr:`detector`.
            min_pixels (:obj:`int`, optional):
                Minimum number of pixels without signal needed for the
                measurement.

        Returns:
            :obj:`float`: The excess variance in the units of :attr:`rn2img`,
            or None if there are too few pixels without signal.
        """
        rate = self.image[i] / self.exptime
        rn2img = self.rn2img[i]
        do_not_use = self.spectrograph.bitmask()['DO_NOT_USE']
        gpm = ((self.dq[i] & do_not_use) == 0) & (rn2img > 0)
        # The selection threshold is in DN/s, so the count rate is used
        free = procimg.signal_free_pixels(rate, gpm, 0.003, box=15, edge=16)
        nfree = np.sum(free)
        if nfree < min_pixels:
            log.warning(f'{self.detector[i].name}: only {nfree} pixels without signal; cannot '
                        'measure the excess readnoise.')
            return None
        log.warning(f'{self.detector[i].name}: no other exposure with the same configuration '
                    'is listed in the PypeIt file, so the excess readnoise cannot be measured on '
                    'the exposure differences.  Measuring it on this exposure only, which '
                    'overestimates the noise if the pixels without signal contain faint fixed '
                    'structure.')
        # The readnoise variance is in electrons^2; see build_rn2img
        electrons = rate * self.electrons_per_rate(i)
        return procimg.excess_variance(electrons[free], rn2img[free])

    def build_dq(self):
        """
        Build the data quality image from the JWST pipeline output.

        Reads the pre-computed ``DQ`` extension from the calibration FITS file.
        The result is stored as :attr:`dq` and later used to build the bitmask.


        Returns:
            `numpy.ndarray`_: DQ flags image.  Shape is
            ``(nimg, nspec, nspat)`` when all detectors have the same pixel
            dimensions; a 1-D object array of length ``nimg`` whose elements
            are integer 2-D arrays when the detectors differ in size.
        """

        _, dq, _, _, _, _ = self.spectrograph.get_rawimage(self.filename, self.det, keys='DQ')
        if self.nimg == 1:
            dq = np.expand_dims(dq, 0)

        # Return uniform int array when all shapes match, else 1-D object array.
        if hasattr(dq, 'ndim') and dq.ndim > 1:
            return np.array(dq, dtype=int)
        # dq is a 1-D object array (different shapes per detector)
        out = np.empty(self.nimg, dtype=object)
        for i in range(self.nimg):
            out[i] = np.array(dq[i], dtype=int)
        return out


    def flatfield(self, flatimages, slits=None, force=False, debug=False):
        """
        Divide the image by the pixel-flat normalization array.

        Unlike the base-class implementation, this method applies *only* the
        pixel-flat normalization (``pixelflat_norm``).  Slit-illumination
        corrections, spectral-response corrections, and spatial-flexure
        offsets are all handled upstream by the JWST pipeline and are therefore
        skipped here.

        As in the base class, the flat correction is recorded in the count
        scaling (:attr:`img_scale`), which already holds the conversion from
        electrons to image counts (see :func:`counts_per_electron`), and
        :attr:`rn2img` is kept in detector units (electrons²); the count
        scaling is applied to the variance in :func:`build_ivar`.

        Args:
            flatimages (:class:`~pypeit.flatfield.FlatImages`):
                Flat-field images.  Must contain a non-``None``
                ``pixelflat_norm`` array.
            slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
                Not used; present for interface compatibility with the base
                class.
            force (:obj:`bool`, optional):
                Force flat-fielding even if already applied.
            debug (:obj:`bool`, optional):
                Not used; present for interface compatibility.

        Returns:
            `numpy.ndarray`_: Boolean array flagging pixels where
            ``pixelflat_norm`` was ≤ 0 (``True`` = bad pixel).
        """
        step = inspect.stack()[0][3]
        if self.steps[step] and not force:
            # Already field flattened
            log.warning('Image was already flat fielded.')
            return

        # Check input
        if flatimages.pixelflat_norm is None:
            # We cannot do any flat-field correction without a pixel flat (yet)
            raise PypeItError("Flat fielding desired but not generated/provided.")

        # Apply flat-field correction
        total_flat = flatimages.pixelflat_norm
        # The count scaling already holds the conversion from electrons to the
        # image counts (see process and counts_per_electron)
        flat_scale = np.expand_dims(utils.inverse(total_flat), 0)
        self.img_scale = flat_scale if self.img_scale is None else self.img_scale * flat_scale
        self.image[0], flat_bpm = flat.flatfield(self.image[0], total_flat)
        self.steps[step] = True
        return flat_bpm

    def build_ivar(self):
        """
        Generate the inverse variance in the image.

        Wraps :func:`~pypeit.core.procimg.base_variance` and
        :func:`~pypeit.core.procimg.variance_model`.  As in the base class, the
        shot noise is computed from the image counts, so that the variance of
        the processed image is consistent with the variance computed downstream
        from the sky and object models.  Unlike the base class, the dark
        current is not included: the dark is subtracted by the JWST pipeline,
        and its noise is included in :attr:`rn2img` by
        :func:`estimate_readnoise`.

        Returns:
            `numpy.ndarray`_: The inverse variance of the processed image.
        """
        _counts = self.image if self.par['shot_noise'] else None
        self.base_var = procimg.base_variance(self.rn2img, count_scale=self.img_scale)
        var = procimg.variance_model(
            self.base_var, counts=_counts, count_scale=self.img_scale,
            noise_floor=self.par['noise_floor']
        )
        return utils.inverse(var)

    def trim(self, force=False):
        """
        Trim image attributes to include only the science data.

        Instead of delegating to the base-class :func:`~RawImage.trim` (which
        calls ``np.array([procimg.trim_frame(...)])`` and fails when per-detector
        images have different shapes), this override:

        1. Marks the slit bounding box in :attr:`datasec_img` for each
           detector using the ``slit_slices`` stored by :func:`process`.
        2. Calls :func:`~pypeit.core.procimg.trim_frame` on each detector
           image independently, leaving the trimmed results as a list of
           2-D arrays (one per detector) rather than a single stacked array.

        Applies to :attr:`image`, :attr:`rn2img` (if it exists),
        :attr:`dq` (if it exists),
        :attr:`proc_var` (if it exists), and :attr:`datasec_img`.

        Args:
            force (:obj:`bool`, optional):
                Force the image to be trimmed, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        if self.rawimage is not None and self.image.shape != self.rawimage.shape:
            self.steps[step] = True
            log.warning('Image shape does not match raw image.  Assuming it was already trimmed.')
            return
        if self.steps[step] and not force:
            log.warning('Image was already trimmed.')
            return

        # Mark slit bounding boxes in datasec_img per detector so that
        # trim_frame removes everything outside the slit region.
        for i in range(self.nimg):
            spat_start, spat_end, spec_start, spec_end =  self.slit_slices[i] if i < len(self.slit_slices) else self.slit_slices[0]
            self.datasec_img[i] = np.zeros_like(self.datasec_img[i], dtype=int)
            self.datasec_img[i][spec_start:spec_end, spat_start:spat_end] = self.detector[i].det

        self.image = [procimg.trim_frame(i, d < 1) for i, d in zip(self.image, self.datasec_img)]
        if self.nimg == 1:
            self.image = np.expand_dims(self.image[0], 0)

        if self.rn2img is not None:
            self.rn2img = [procimg.trim_frame(r, d < 1) for r, d in zip(self.rn2img, self.datasec_img)]
            if self.nimg == 1:
                self.rn2img = np.expand_dims(self.rn2img[0], 0)
        if self.dq is not None:
            self.dq = [procimg.trim_frame(dq, d < 1) for dq, d in zip(self.dq, self.datasec_img)]
            if self.nimg == 1:
                self.dq = np.expand_dims(self.dq[0], 0)
        if self.proc_var is not None:
            self.proc_var = [procimg.trim_frame(p, d < 1) for p, d in zip(self.proc_var, self.datasec_img)]
            if self.nimg == 1:
                self.proc_var = np.expand_dims(self.proc_var[0], 0)
        # NOTE: This must be done last because the untrimmed image is used for
        # deciding what to trim!
        self.datasec_img = [procimg.trim_frame(d, d < 1) for d in self.datasec_img]
        if self.nimg == 1:
            self.datasec_img = np.expand_dims(self.datasec_img[0], 0)

        self.steps[step] = True

    def orient(self, force=False):
        """
        Orient image attributes such that they follow the ``PypeIt`` convention
        with spectra running blue (down) to red (up) and with orders decreasing
        from high (left) to low (right).

        Applies in-place to :attr:`image`, :attr:`rn2img` (if set),
        :attr:`dq` (if set),
        :attr:`proc_var` (if set), and :attr:`datasec_img`.

        .. note::

            This overrides the base-class implementation because, after
            :func:`trim`, each image attribute is stored as a Python *list*
            of per-detector 2-D arrays rather than a stacked NumPy array.
            The base-class orient operates on stacked arrays and would fail
            here.

        Args:
            force (:obj:`bool`, optional):
                Force the image to be re-oriented, even if the step log
                (:attr:`steps`) indicates that it already has been.
        """
        step = inspect.stack()[0][3]
        # Check if already oriented
        if self.steps[step] and not force:
            log.warning('Image was already oriented.')
            return

        if self.nimg == 1:
            super().orient(force=force)
        else:
            # Orient the image to have blue/red run bottom to top
            self.image = [self.spectrograph.orient_image(d, i)
                                   for d, i in zip(self.detector, self.image)]
            if self.rn2img is not None:
                self.rn2img = [self.spectrograph.orient_image(d, i)
                                        for d, i in zip(self.detector, self.rn2img)]
            if self.dq is not None:
                self.dq = [self.spectrograph.orient_image(d, i)
                                    for d, i in zip(self.detector, self.dq)]
            if self.proc_var is not None:
                self.proc_var = [self.spectrograph.orient_image(d, i)
                                          for d, i in zip(self.detector, self.proc_var)]
            self.datasec_img = [self.spectrograph.orient_image(d, i)
                                         for d, i in zip(self.detector, self.datasec_img)]
        self.steps[step] = True

    def build_mosaic(self):
        """
        Resample per-detector NIRSpec images into a single mosaic.

        This is a NIRSpec-specific override of the base-class
        :func:`~RawImage.build_mosaic`.  Unlike the base class, which relies
        on pre-computed mosaic transforms stored in :attr:`mosaic`, this
        method derives the mosaic geometry directly from the slit bounding
        boxes in :attr:`slit_slices`, so that per-detector images of
        potentially different sizes (after :func:`trim` and :func:`orient`)
        are placed correctly in the mosaic canvas.

        After :func:`trim` and :func:`orient`, each detector image is stored
        as a 2-D array in a Python list.  This method:

        1. Computes the mosaic canvas shape, shifts, and
           :func:`~pypeit.core.mosaic.build_image_mosaic_transform` transforms
           from the slit geometry (spectral sizes per detector, spatial offset
           between detectors derived from ``slit_slices``, and the fixed
           ``xgap`` detector parameter).
        2. Updates :attr:`mosaic` *in place* with the computed shape, shifts,
           and transforms.
        3. Calls :func:`~pypeit.core.mosaic.build_image_mosaic` for
           :attr:`image`, :attr:`datasec_img`, :attr:`det_img`, and all
           available variance/flag arrays (:attr:`rn2img`,
           :attr:`dq`, :attr:`dark`, :attr:`dark_var`, :attr:`proc_var`,
           :attr:`base_var`).
        4. Wraps each mosaiced 2-D result in a leading axis so that all arrays
           have shape ``(1, nspec_mosaic, nspat_mosaic)``, setting
           :attr:`nimg` to ``1`` and clearing the per-detector internals
           (:attr:`ronoise`, :attr:`rawimage`, :attr:`rawdatasec_img`,
           :attr:`oscansec_img`) that are no longer valid after mosaicing.

        :attr:`slit_slices` must have been populated by :func:`process`
        (and the images trimmed and oriented) before this method is called.

        Raises:
            :class:`~pypeit.exceptions.PypeItError`:
                If the images have not yet been trimmed and oriented, or if
                :attr:`slit_slices` is ``None`` / contains fewer entries than
                the number of detectors.
        """

        if self.nimg == 1:
            # NOTE: This also catches cases where the mosaicing has already been
            # performed.
            log.warning('There is only one image, so there is nothing to mosaic!')
            return

        # Check that the mosaicing is allowed
        if not self.steps['trim'] or not self.steps['orient']:
            raise PypeItError('Images must be trimmed and PypeIt-oriented before mosaicing.')

        if self.slit_slices is None or len(self.slit_slices) < self.nimg:
            raise PypeItError('slit_slices must be set and have the same number '
                              'of entries as the number of images to mosaic.')

        # get info about the slit slices
        ss = self.slit_slices
        spat_offset = ss[1][2] - ss[0][2]
        detector_gap = int(self.mosaic.detectors[0]['xgap'])

        # update mosaic transformation now that we have more info
        rotation = [0., 0.]
        shape = (self.image[0].shape[0] + self.image[1].shape[0] + detector_gap,
                 np.max([self.image[0].shape[1], self.image[1].shape[1]]) + np.abs(spat_offset))
        if spat_offset >= 0:
            # Detector nrs2 starts at a larger spatial value than detector nrs1
            shift = [(float(spat_offset), 0.), (0, float(self.image[0].shape[0] + detector_gap))]
        else:
            # Detector nrs1 starts at larger spatial value than detector nrs2
            shift = [(0., 0.), (float(np.abs(spat_offset)), float(self.image[0].shape[0] + detector_gap))]

        msc_sft = [None]*self.nimg
        msc_rot = [None]*self.nimg
        msc_tfm = [None]*self.nimg
        for i in range(self.nimg):
            msc_sft[i] = shift[i]
            msc_rot[i] = rotation[i]
            msc_tfm[i] = build_image_mosaic_transform(shape, msc_sft[i], msc_rot[i], (1,1))

        # update
        if self.mosaic is not None:
            self.mosaic.shape = shape
            self.mosaic.shift = np.array(msc_sft)
            self.mosaic.tform = np.array(msc_tfm)


        # Create images that will track which detector contributes to each pixel
        # in the mosaic.  These images are created here first *before*
        # `self.image` is mosaiced below. NOTE: This assumes there is no overlap
        # in the detector mosaic (which should be true).
        self.det_img = [np.full(img.shape, d.det, dtype=int) for img,d in zip(self.image, self.detector)]

        # Transform the image data to the mosaic frame.  This call determines
        # the shape of the mosaic image and adjusts the relative transforms to
        # the absolute mosaic frame.
        self.image, _, _img_npix, _tforms = build_image_mosaic(self.image, self.mosaic.tform,
                                                               mosaic_shape=self.mosaic.shape,
                                                               order=self.mosaic.msc_ord)
        # Maintain dimensionality
        self.image = np.expand_dims(self.image, 0)

        # For the remaining transforms, we can use the first call to skip over
        # the need to determine the output mosaic shape and the adjusted
        # transforms.

        # Get the pixels associated with each amplifier
        self.datasec_img = build_image_mosaic([_datasec_img.astype(int) for _datasec_img in self.datasec_img], _tforms,
                                              mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
        self.datasec_img = np.expand_dims(np.round(self.datasec_img).astype(int), 0)

        # Get the pixels associated with each detector
        self.det_img = build_image_mosaic([_det_img.astype(float) for _det_img in self.det_img], _tforms,
                                          mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
        self.det_img = np.expand_dims(np.round(self.det_img).astype(int), 0)

        # Transform all the variance arrays, as necessary
        if self.rn2img is not None:
            self.rn2img = build_image_mosaic(self.rn2img, _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.rn2img = np.expand_dims(self.rn2img, 0)
        if self.dq is not None:
            self.dq = build_image_mosaic([_dq.astype(float) for _dq in self.dq], _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.dq = np.expand_dims(np.round(self.dq).astype(int), 0)
        if self.dark is not None:
            self.dark = build_image_mosaic(self.dark, _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.dark = np.expand_dims(self.dark, 0)
        if self.dark_var is not None:
            self.dark_var = build_image_mosaic(self.dark_var, _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.dark_var = np.expand_dims(self.dark_var, 0)
        if self.proc_var is not None:
            self.proc_var = build_image_mosaic(self.proc_var, _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.proc_var = np.expand_dims(self.proc_var, 0)
        if self.base_var is not None:
            self.base_var = build_image_mosaic(self.base_var, _tforms, mosaic_shape=self.mosaic.shape, order=self.mosaic.msc_ord)[0]
            self.base_var = np.expand_dims(self.base_var, 0)

        # TODO: Mosaicing means that many of the internals are no longer
        # valid/useful.  Specifically, I set ronoise, rawimage, rawdatsec_img,
        # and oscansec_img to None, which will force the code to barf if some of
        # the methods that use these are called after the mosaicing.
        self.ronoise = None
        self.rawimage = None
        self.rawdatasec_img = None
        self.oscansec_img = None
        self.nimg = 1
        self.steps[inspect.stack()[0][3]] = True

    def process(self, par, bpm=None, scattlight=None, flatimages=None, bias=None,
                slits=None, dark=None, mosaic=False, slit_slices=None, slit_platescale=None,
                slit_units=None, debug=False):
        """
        Process JWST NIRSpec data into a :class:`~pypeit.images.pypeitimage.PypeItImage`.

        This is the NIRSpec-specific override of :func:`RawImage.process`.
        Many standard calibration steps (gain conversion, pattern subtraction,
        overscan subtraction, bias, dark, scattered-light subtraction, and
        spatial-flexure correction) are skipped because they are handled
        upstream by the JWST pipeline.  Only the steps listed below are
        performed.

        The processing steps applied, in order:

            #. :func:`build_rn2img`: Readnoise variance image read from
               ``VAR_RNOISE`` (converted to electrons²; see
               :func:`electrons_per_rate`).

            #. :func:`estimate_readnoise`: Add the excess noise measured on
               the pixels without signal to the readnoise variance (only if
               ``par['empirical_rn']`` is True).

            #. :func:`trim`: Trim to the slit bounding boxes defined by
               ``slit_slices``.

            #. :func:`orient`: Orient to the ``PypeIt`` convention
               ``(nspec, nspat)``.

            #. :func:`build_mosaic`: Resample per-detector images into a single
               mosaic (only when ``nimg > 1`` and ``mosaic=True``).

            #. :func:`counts_per_electron`: Set the count scaling
               (:attr:`img_scale`) to the conversion from electrons to image
               counts.

            #. :func:`flatfield`: Apply ``pixelflat_norm`` correction (when
               requested via ``par``), which is included in the count
               scaling.

            #. :func:`build_ivar`: Construct the inverse variance using the
               readnoise variance image and the shot noise of the image
               counts.

            #. :func:`~pypeit.images.pypeitimage.PypeItImage.build_crmask`:
               Generate a cosmic-ray mask (when ``par['mask_cr']`` is True).

        Args:
            par (:class:`~pypeit.par.pypeitpar.ProcessImagesPar`):
                Parameters that dictate the processing of the images.
            bpm (`numpy.ndarray`_, optional):
                Bad-pixel mask to *overwrite* the default mask for this
                spectrograph.  The shape must match a trimmed and oriented
                processed image.
            scattlight (:class:`~pypeit.scattlight.ScatteredLight`, optional):
                Not used; a warning is issued if ``par['subtract_scattlight']``
                is True.
            flatimages (:class:`~pypeit.flatfield.FlatImages`, optional):
                Flat-field images.  Required when ``par['use_pixelflat']`` is
                True.
            bias (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                Not used; a warning is issued if ``par['use_biasimage']`` is
                True.
            slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
                Not used directly; a warning is issued if
                ``par['spat_flexure_correct']`` is True.
            dark (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                Not used; a warning is issued if ``par['use_darkimage']`` is
                True.
            mosaic (:obj:`bool`, optional):
                When ``nimg > 1``, resample the per-detector images into a
                single mosaic.  Default is ``False``.
            slit_slices (:obj:`list`, optional):
                List of ``(spat_start, spat_end, spec_start, spec_end)``
                tuples (0-indexed, exclusive end) giving the bounding box of
                the slit in the full detector pixel frame, one entry per
                detector.  Used by :func:`trim`.
            slit_platescale (:obj:`float`, optional):
                Along-slit platescale (arcsec/pixel) of the slit being
                processed (see
                :func:`~pypeit.spectrographs.jwst_nirspec.JWSTNIRSpecSpectrograph.get_slit_platescale`).
                If provided, it replaces the nominal platescale of the
                detector(s) (and mosaic).  This is needed for the full-frame
                science and background images, for which the slit is not
                known when the image is read.  If None, the platescale
                returned by
                :func:`~pypeit.spectrographs.jwst_nirspec.JWSTNIRSpecSpectrograph.get_rawimage`
                is used.
            slit_units (:obj:`str`, optional):
                Units of the flat-fielded image (``MJy`` per pixel, because
                the flat field includes the photometric conversion; see
                :func:`~pypeit.calibrations.NIRSpecSlitCalibrations.get_slit_slices`),
                recorded in the ``units`` of the returned image.  Without
                flat fielding, the image is in DN (``ADU``).  If None and the
                image is flat fielded, the units are recorded as ``unknown``.
            debug (:obj:`bool`, optional):
                Run in debug mode.

        Returns:
            :class:`~pypeit.images.pypeitimage.PypeItImage`: The processed
            image.
        """

        self.slit_slices = slit_slices

        # Update the platescale for this slit
        if slit_platescale is not None:
            for d in (self.detector if self.mosaic is None else [*self.detector, self.mosaic]):
                d.platescale = float(slit_platescale)

        # Set input to attributes
        self.par = par

        # Check the input
        if self.par['use_biasimage']:
            log.warning('use_biasimage=True but NO bias subtraction is performed for NIRSpec data!')
        if self.par['use_darkimage']:
            log.warning('use_darkimage=True but NO dark subtraction is performed for NIRSpec data!')
        if self.par['subtract_scattlight']:
            log.warning('subtract_scattlight=True but NO scattered light subtraction is performed for NIRSpec data!')
        if self.par['spat_flexure_correct']:
            log.warning('spat_flexure_correct=True but NO spatial flexure correction is performed for NIRSpec data!')
        if self.use_flat and flatimages is None:
            raise PypeItError('Flat-field corrections requested but no flat-field images generated '
                              'or provided.  Make sure you have flat-field images in your PypeIt file!')

        if self.nimg > 1 and not mosaic and (self.use_flat or self.use_slits):
            raise PypeItError('Mosaicing must be performed if multiple detectors are processed and '
                              'either flat-fielding or spatial flexure corrections are applied.')
        if self.nimg == 1 and mosaic:
            log.warning('Only processing a single detector; mosaicing is ignored.')

        fname_txt = (
            '\n' + '\n'.join([Path(f).name for f in self.filename])
            if isinstance(self.filename, list) else Path(self.filename).name
        )
        log.info(f'Performing basic image processing on {fname_txt}')

        # get dq flag image from jwst output. It used to update the PypeIt bitmask
        self.dq = self.build_dq()

        #  - Convert from rates to counts
        self.image *= self.exptime


        #   - Initialize the variance images.
        self.rn2img = self.build_rn2img()
        #   - Add the excess noise measured on the pixels without signal.
        #     This must be done on the full-frame image, before trimming.
        if self.par['empirical_rn']:
            self.estimate_readnoise()

        #   - Trim to the data region.  This trims the image, rn2img, proc_var,
        #     var, and datasec_img.
        if self.par['trim']:
            self.trim()

        #   - Re-orient to PypeIt convention. This re-orients the image, rn2img,
        #     proc_var, var, and datasec_img.
        if self.par['orient']:
            self.orient()

        # Create the mosaic images.  This *must* come after trimming and
        # orienting and before determining the spatial flexure shift and
        # applying any flat-fielding.
        if self.nimg > 1 and mosaic:
            self.build_mosaic()

        # - Load the bpm if provided (this is done here because bpm is already mosaiced)
        if bpm is not None:
            self._bpm = bpm
            if self._bpm.ndim == 2:
                self._bpm = np.expand_dims(self._bpm, 0)
        # set to zero the value of self.image where the bpm is true
        self.image[self.bpm == 1.] = 0.0

        # The variance images are in electrons^2, while the image is the count
        # rate times the exposure time: set the count scaling to the conversion
        # from electrons to image counts.  This must come after mosaicing.
        self.img_scale = self.counts_per_electron()

        # Flat-field the data.  This propagates the flat-fielding corrections to
        # the variance.  The returned bpm is propagated to the PypeItImage
        # bitmask below.
        flat_bpm = self.flatfield(flatimages, slits=slits, debug=debug) if self.use_flat else None

        # Calculate the inverse variance
        self.ivar = self.build_ivar()

        # Units of the processed image: the flat field includes the photometric
        # conversion, so the flat-fielded image is in the units of the slit in
        # the JWST _cal.fits file; otherwise, it is in DN
        if not self.use_flat:
            units = 'ADU'
        elif slit_units is None:
            log.warning('The units of the slit are not known; the units of the flat-fielded '
                        'image are recorded as unknown.')
            units = 'unknown'
        else:
            units = slit_units

        # Generate a PypeItImage.
        # NOTE: To reconstruct the variance model, you need base_var, image,
        # img_scale, noise_floor, and shot_noise.
        _det, _image, _ivar, _datasec_img, _det_img, _rn2img, _base_var, _img_scale, _bpm, _dq \
            = self._squeeze()
        # NOTE: BPM MUST BE A BOOLEAN!
        pypeitImage = pypeitimage.PypeItImage(_image, ivar=_ivar, amp_img=_datasec_img,
                                              det_img=_det_img, rn2img=_rn2img, base_var=_base_var,
                                              img_scale=_img_scale, detector=_det,
                                              spat_flexure=self.spat_flexure_shift,
                                              PYP_SPEC=self.spectrograph.name,
                                              units=units,
                                              exptime=self.exptime,
                                              noise_floor=self.par['noise_floor'],
                                              shot_noise=self.par['shot_noise'],
                                              bpm=_bpm.astype(bool),
                                              filename=','.join(self.filename) if isinstance(self.filename,
                                                                                             list) else self.filename)

        pypeitImage.rawheadlist = self.headarr
        pypeitImage.process_steps = [key for key in self.steps.keys() if self.steps[key]]


        # update mask with the bits from jwst
        bit = self.spectrograph.bitmask()
        pypeitImage.update_mask('BPM', indx=(_dq&bit['DO_NOT_USE']).astype(bool))
        # pypeitImage.update_mask('BPM', indx=(_dq & bit['JUMP_DET']).astype(bool))
        pypeitImage.update_mask('BPM', indx=(_dq & bit['HOT']).astype(bool))
        pypeitImage.update_mask('BPM', indx=(_dq & bit['DEAD']).astype(bool))
        # pypeitImage.update_mask('SATURATION', indx=(_dq&bit['SATURATED']).astype(bool))

        if flat_bpm is not None:
            pypeitImage.update_mask('BADSCALE', indx=flat_bpm)

        # Return
        return pypeitImage


