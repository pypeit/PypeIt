""" Module for the PypeItImage include its Mask

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from IPython import embed

import numpy as np

from astropy.io import fits

from pypeit import log
from pypeit import PypeItError
from pypeit.images.imagebitmask import ImageBitMaskArray
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.mosaic import Mosaic
from pypeit.core import procimg
from pypeit.display import display
from pypeit import datamodel
from pypeit.calibframe import CalibFrame
from pypeit import utils


class PypeItImage(datamodel.DataContainer):
    r"""
    Container class for processed PypeIt images and associated data.

    Image data can be either from a single detector, multiple detectors arranged
    in a 3D array, or multiple detectors resampled to a single mosaic image.
    The orientation of the images is always spectral pixels along the first axis
    and spatial pixels along the second axis; i.e., the shape is :math:`(N_{\rm
    spec},N_{\rm spat})`.

    Class instantiation only requires the ``image`` data; all other elements of
    the datamodel are completely optional.  If not defined, the datamodel
    elements are set to None, with the exception of the image mask (see below).
    Any code that uses a ``PypeItImage`` and accesses the datamodel components
    *must* be able to handle when any of the values are None.

    The datamodel components are:

    .. include:: ../include/class_datamodel_pypeitimage.rst

    Regardless of whether or not it is provided directly (see ``fullmask``), the
    image mask is always instantiated.  If ``fullmask`` is not provided, this
    instantiation begins with all values being unmasked.  Although the class
    allows direct access/manipulation of ``fullmask`` (see
    :class:`~pypeit.images.imagebitmask.ImageBitMaskArray`), convenience
    functions are provided to interface with the underlying object;  see
    :func:`update_mask` and :func:`select_flag`, as well as
    :class:`~pypeit.images.imagebitmask.ImageBitMask` for the valid flag names.
    
    Additionally, pixels can be flagged on instantiation as being part of a
    bad-pixel mask (``bpm``), a cosmic ray hit (``crmask``), or a user-level
    bad-pixel mask (``usermask``).  Importantly, if both ``fullmask`` and one of
    these masks are provided, the default behavior is to *add*, e.g., the
    ``crmask`` to the list of already flagged CRs provided by ``fullmask`` (if
    there are any).  To remove any of the relevant flags before including the
    new flags in ``fullmask`` use ``clean_mask``.  See the class parameters
    below.

    The following lists only those parameters that are *not* part of the class
    datamodel (see above).
    
    Args:
        bpm (`numpy.ndarray`_, optional):
            The image bad-pixel mask, which typically selects image values that
            contain detector artifacts.  This is a boolean array that must have
            the same shape as ``image``.
        crmask (`numpy.ndarray`_, optional):
            A boolean array selecting pixels that contain cosmic-ray hits.
            Shape must match ``image``.
        usermask (`numpy.ndarray`_, optional):
            A boolean array selecting pixels that the user wishes to ignore.
            Shape must match ``image``.
        clean_mask (:obj:`bool`, optional):
            If true, first remove any existing BPM, CR, or USER mask from
            ``fullmask`` before including the masks provided by ``bpm``,
            ``crmask``, or ``usermask``.

    Attributes:
        files (:obj:`list`):
            List of source files
        rawheadlst (:obj:`list`):
            List containing headers of the raw image file.  If the source data
            is a stack of multiple files, this is the set of headers for the
            *last* file in the list.
        process_steps (:obj:`list`):
            List of steps executed during processing of the image data; see
            :class:`~pypeit.images.rawimage.RawImage.process`.
    """

    # TODO These docs are confusing. The __init__ method needs to be documented just as it is for
    # every other class that we have written in PypeIt, i.e. the arguments all need to be documented. They are not
    # documented here and instead we have the odd Args documentation above. 
    version = '1.3.1'
    """Datamodel version number"""

    datamodel = {'PYP_SPEC': dict(otype=str, descr='PypeIt spectrograph name'),
                 'image': dict(otype=np.ndarray, atype=np.floating, descr='Primary image data'),
                 'ivar': dict(otype=np.ndarray, atype=np.floating,
                              descr='Inverse variance image'),
                 'nimg': dict(otype=np.ndarray, atype=np.integer,
                              descr='If a combination of multiple images, this is the number of '
                                    'images that contributed to each pixel'),
                 'amp_img': dict(otype=np.ndarray, atype=np.integer,
                                 descr='Provides the amplifier that contributed to each pixel.  '
                                       'If this is a detector mosaic, this must be used in '
                                       'combination with ``det_img`` to select pixels for a '
                                       'given detector amplifier.'),
                 'det_img': dict(otype=np.ndarray, atype=np.integer,
                                 descr='If a detector mosaic, this image provides the detector '
                                       'that contributed to each pixel.'),
                 'rn2img': dict(otype=np.ndarray, atype=np.floating,
                                descr='Read noise squared image'),
                 'base_var': dict(otype=np.ndarray, atype=np.floating,
                                  descr='Base-level image variance, excluding count shot-noise'),
                 'img_scale': dict(otype=np.ndarray, atype=np.floating,
                                   descr='Image count scaling applied (e.g., 1/flat-field)'),
                 'fullmask': dict(otype=ImageBitMaskArray, descr='Image mask'),
                 'detector': dict(otype=(DetectorContainer, Mosaic),
                                  descr='The detector (see :class:`~pypeit.images.detector_container.DetectorContainer`) '
                                        'or mosaic (see :class:`~pypeit.images.mosaic.Mosaic`) '
                                        'parameters'),
                 'units': dict(
                     otype=str,
                     descr='Units of the processed image (e.g., e-, ADU, '
                           'or MJy/sr)'
                 ),
                 # TODO: Consider forcing exptime to be a float.
                 'exptime': dict(otype=(int, float), descr='Effective exposure time (s)'),
                 'noise_floor': dict(otype=float, descr='Noise floor included in variance'),
                 'shot_noise': dict(otype=bool, descr='Shot-noise included in variance'),
                 'spat_flexure': dict(otype=float,
                                      descr='Shift, in spatial pixels, between this image '
                                            'and SlitTrace'), 
                 'filename': dict(otype=str, descr='Filename for the image'),
                 'rel_scaleImg': dict(otype=np.ndarray, atype=np.floating,
                                  descr='Image used to apply a relative scaling to the science '
                                        'image to correct its spectral illumination. Currently '
                                        'only used for IFU reductions. This is calculated and '
                                        'updated during object finding.'),
                 'flex_shift': dict(otype=np.ndarray, atype=np.floating,
                                    descr='Array of global spectral shifts (pixels) of the '
                                          'wavelength array at the center of each slit to '
                                          'correct for spectral flexure. This is calculated '
                                          'using the sky spectrum, therefore, updated during '
                                          'object finding/extraction.')
                 }
    """Data model components."""

    internals = ['process_steps', 'files', 'rawheadlist']

    @classmethod
    def from_pypeitimage(cls, pypeitImage):
        """
        Instantiate the object from an existing :class:`PypeItImage`.

        This allows for the general construction of a :class:`PypeItImage` that
        can then be subsequently decorated by an appropriate type with default
        attributes.  See, e.g., :class:`~pypeit.images.buildimage.ArcImage`.

        Note that this is *not* a deep copy.

        Args:
            pypeitImage (:class:`PypeItImage`):
                The input image to convert into the appropriate type.
        """
        _d = {}
        for key in pypeitImage.datamodel.keys():
            if pypeitImage[key] is None:
                continue
            _d[key] = pypeitImage[key]
        # Instantiate using the derived class
        self = cls(**_d)
        # Copy the PypeItImage internals
        for attr in pypeitImage.internals:
            setattr(self, attr, getattr(pypeitImage, attr))
        # Done
        return self

    # TODO This init method needs proper docs, which includes every optional argument. See my comment above. 
    def __init__(self, image, ivar=None, nimg=None, amp_img=None, det_img=None, rn2img=None,
                 base_var=None, img_scale=None, fullmask=None, detector=None, spat_flexure=None,
                 filename=None, PYP_SPEC=None, units=None, exptime=None, noise_floor=None, 
                 shot_noise=None, bpm=None, crmask=None, usermask=None, clean_mask=False):

        if image is None:
            raise PypeItError('Must provide an image when instantiating PypeItImage.')

        # Instantiate as an empty DataContainer
        super().__init__()

        # Get the list of arguments and values provided to the instantiation call.
        args, values = utils.init_arg_values()
        # Loop through them all and assign them directly to attributes of the
        # class if they're part of the datamodel and *not* None.
        for key in args[1:]:
            if key in self.datamodel and values[key] is not None:
                setattr(self, key, values[key])

        # Make sure all the relevant arrays have the same shape
        for attr in ['ivar', 'nimg', 'amp_img', 'det_img', 'rn2img', 'base_var', 'img_scale',
                     'fullmask']:
            _arr = getattr(self, attr)
            if _arr is not None and _arr.shape != self.shape:
                raise PypeItError(f'Attribute {attr} does not match image shape.')

        # Make sure the units are defined
        if self.units is None:
            self.units = 'e-'

        # Reset the masks if they're provided.
        if fullmask is None:
            self.reinit_mask()

        if bpm is not None:
            if not np.issubdtype(bpm.dtype, np.bool_) and not np.issubdtype(bpm.dtype, bool):
                raise PypeItError('CODING ERROR: bpm entry in PypeItImage must have boolean type')
            if clean_mask:
                self.update_mask('BPM', action='turn_off')
            self.update_mask('BPM', indx=bpm)
        if crmask is not None:
            if not np.issubdtype(crmask.dtype, np.bool_) and not np.issubdtype(crmask.dtype, bool):
                raise PypeItError('CODING ERROR: crmask entry in PypeItImage must have boolean type')
            if clean_mask:
                self.update_mask('CR', action='turn_off')
            self.update_mask('CR', indx=crmask)
        if usermask is not None:
            if not np.issubdtype(usermask.dtype, np.bool_) and not np.issubdtype(usermask.dtype, bool):
                raise PypeItError('CODING ERROR: usermask entry in PypeItImage must have boolean type')
            if clean_mask:
                self.update_mask('USER', action='turn_off')
            self.update_mask('USER', indx=crmask)

    def _bundle(self):
        """
        Package the datamodel for writing.

        Returns:
            :obj:`list`: A list of dictionaries, each list element is written to
            its own fits extension. See
            :class:`~pypeit.datamodel.DataContainer`.
        """
        keys = list(self.keys())
        # Primary image
        d = [dict(image=self.image)]
        keys.remove('image')

        # Rest of the datamodel
        for key in keys:
            # Skip None
            if self[key] is None:
                continue
            # Array?
            if self.datamodel[key]['otype'] == np.ndarray \
                    or isinstance(self[key], datamodel.DataContainer):
                d.append({key : self[key]})
            else: # Add to header of the primary image
                d[0][key] = self[key]

        # TODO: Add `files` and `process_steps`?

        # Return
        return d

    @classmethod
    def from_hdu(cls, hdu, chk_version=True, hdu_prefix=None):
        """
        Instantiate the object from an HDU extension.

        This overrides the base-class method. Overriding this method
        is preferrable to overriding the ``_parse`` method because it
        makes it easier to deal with the multiple
        :class:`~pypeit.datamodel.DataContainer` objects contained by
        :class:`PypeItImage`.

        Args:
            hdu (`astropy.io.fits.HDUList`_, `astropy.io.fits.ImageHDU`_, `astropy.io.fits.BinTableHDU`_):
                The HDU(s) with the data to use for instantiation.
            chk_version (:obj:`bool`, optional):
                If True, raise an error if the datamodel version or
                type check failed. If False, throw a warning only.
            hdu_prefix (:obj:`str`, optional):
                Only parse HDUs with extension names matched to this prefix. If
                None, :attr:`hdu_prefix` is used. If the latter is also None, no
                prefix is expected.
        """
        # TODO: Is there a way to read the mask array directly using the
        # ext_pseudo functionality?
        # Set the default hdu prefix if none is provided
        _hdu_prefix = cls.hdu_prefix if hdu_prefix is None else hdu_prefix

        # Need to separately parse the mask because it is not called 'MASK'.
        # Set the mask extension name.
        mask_ext = 'FULLMASK' if _hdu_prefix is None else f'{_hdu_prefix}FULLMASK'

        # Get all the extensions
        ext = [h.name for h in hdu] if hasattr(hdu, '__len__') else [hdu.name]

        # Remove the mask extension if it's there
        if mask_ext in ext:
            ext.remove(mask_ext)

        # Parse everything *but* the mask extension
        d, version_passed, type_passed, parsed_hdus \
                = cls._parse(hdu, ext=ext, hdu_prefix=_hdu_prefix)
        cls._check_parsed(version_passed, type_passed, chk_version=chk_version)

        if mask_ext in hdu:
            # If the mask extension exists, parse it
            d['fullmask'] = ImageBitMaskArray.from_hdu(hdu[mask_ext], ext_pseudo='MASK',
                                                       chk_version=chk_version)

        # Instantiate
        return cls.from_dict(d=d)

    @property
    def shape(self):
        """
        Return the primary image shape.
        """
        return self.image.shape

    @property
    def is_multidetector(self):
        """
        Flag if the "image" has more than one detector image that *has not* been
        resampled into a mosaic image.
        """
        return isinstance(self.detector, Mosaic) and self.image.ndim == 3

    @property
    def is_mosaic(self):
        """
        Flag if the image is a mosaic of multiple detectors.
        """
        return isinstance(self.detector, Mosaic) and self.image.ndim == 2

    def build_crmask(self, par, subtract_img=None):
        """
        Identify and flag cosmic rays in the image.

        By default this is a wrapper to :func:`pypeit.core.procimg.lacosmic`.
        When ``par['cr_median_width'] > 1`` it instead calls
        :func:`pypeit.core.procimg.lacosmic_spatial_median_residual`,
        which subtracts a row-local median filter along axis 1 before
        running L.A.Cosmic on the residual.  This catches the bodies of
        extended CR trails (and is well-suited to line-rich frames such
        as arcs and tilts).  Both paths only set the CR bit in
        :attr:`fullmask`; :attr:`image` is left unmodified, so downstream
        consumers must respect the CR flag (e.g., via
        ``select_flag(flag=['BPM', 'CR'])``) to skip the affected pixels.

        The boolean cosmic-ray mask is saved to :attr:`crmask` via
        :meth:`update_mask_cr`.

        Args:
            par (:class:`~pypeit.par.pypeitpar.ProcessImagesPar`):
                Parameters that dictate the processing of the images.  See
                :class:`~pypeit.par.pypeitpar.ProcessImagesPar` for the
                defaults.  Reads ``sigclip``, ``sigfrac``, ``objlim``,
                ``rmcompact``, ``lamaxiter``, ``grow``, and
                ``cr_median_width``.
            subtract_img (`numpy.ndarray`_, optional):
                An image to subtract from the primary image *before* executing
                the cosmic-ray detection algorithm.  If provided, it must have
                the correct shape (see :func:`shape`).

        Returns:
            `numpy.ndarray`_: Boolean array with flagging pixels with identified
            cosmic rays; True mean a CR was flagged.
        """
        if subtract_img is not None and subtract_img.shape != self.shape:
            raise PypeItError('In cosmic-ray detection, image to subtract has incorrect shape.')

        # Image to flag
        use_img = self.image if subtract_img is None else self.image - subtract_img
        # TODO: Is there error in `subtract_img`?  Should this be added to the
        # variance used by LACosmic?
        var = utils.inverse(self.ivar)

        # TODO: What flags should and should not be included in the "bpm" passed
        # to L.A.Cosmic?  For now, I'm doing the simple thing of just using the
        # bad pixel mask, but what other flags from ``fullmask`` should be
        # included?
        bpm = self.fullmask.flagged('BPM')

        # TODO: These saturation and non-linear values are typically for the raw
        # pixel value.  E.g., a saturation of 65535 is because the digitization
        # is for a 16-bit integer.  But this function is called on an image that
        # has likely already been bias-subtracted, etc.  Are we doing this
        # right?
        saturation = self.map_detector_value('saturation')
        nonlinear = self.map_detector_value('nonlinear')

        median_width = int(par['cr_median_width']) if par['cr_median_width'] is not None else 0
        use_residual = median_width > 1

        if self.is_multidetector:
            # If the object has multiple images, need to flag each image individually
            crmask = np.empty(self.shape, dtype=bool)
            for i in range(self.shape[0]):
                if use_residual:
                    crmask[i] = procimg.lacosmic_spatial_median_residual(
                        use_img[i], median_width, varframe=var[i], bpm=bpm[i],
                        sigclip=par['sigclip'], sigfrac=par['sigfrac'], objlim=par['objlim'],
                        remove_compact_obj=par['rmcompact'],
                        maxiter=par['lamaxiter'], grow=par['grow'])
                else:
                    crmask[i] = procimg.lacosmic(
                        use_img[i], saturation=saturation[i], nonlinear=nonlinear[i],
                        bpm=bpm[i], varframe=var[i],
                        maxiter=par['lamaxiter'], grow=par['grow'],
                        remove_compact_obj=par['rmcompact'],
                        sigclip=par['sigclip'], sigfrac=par['sigfrac'],
                        objlim=par['objlim'])
        else:
            if use_residual:
                crmask = procimg.lacosmic_spatial_median_residual(
                    use_img, median_width, varframe=var, bpm=bpm,
                    sigclip=par['sigclip'], sigfrac=par['sigfrac'], objlim=par['objlim'],
                    remove_compact_obj=par['rmcompact'],
                    maxiter=par['lamaxiter'], grow=par['grow'])
            else:
                crmask = procimg.lacosmic(use_img, saturation=saturation, nonlinear=nonlinear,
                                          bpm=bpm, varframe=var, maxiter=par['lamaxiter'],
                                          grow=par['grow'], remove_compact_obj=par['rmcompact'],
                                          sigclip=par['sigclip'], sigfrac=par['sigfrac'],
                                          objlim=par['objlim'])
        # Update the mask (this erases any existing CR mask!)
        self.update_mask_cr(crmask)
        # Return the result
        return crmask

    def map_detector_value(self, attr):
        """
        Provided a detector-specific value, remap it as necessary for numpy
        operations with :attr:`image`.

        Args:
            attr (:obj:`str`):
                Attribute of
                :class:`~pypeit.images.detector_container.DetectorContainer` to
                map to an image, vector, or scalar.

        Returns:
            scalar, `numpy.ndarray`_: An array that can be mapped for use with
            :attr:`image` containing the detector values.
        """
        if isinstance(self.detector, DetectorContainer):
            data = self.detector[attr]
            if np.isscalar(data):
                return data

            # Must be defining the per-amplifier value
            if self.amp_img is None:
                raise PypeItError(f'To remap detector {attr}, object must have amp_img defined.')
            out = np.zeros(self.shape, dtype=type(data[0]))
            for j in range(len(data)):
                out[self.amp_img == j+1] = data[j]
            return out

        # The object holds data from multiple detectors.  Collate the detector
        # data.
        data = [d[attr] for d in self.detector.detectors]

        # Object holds data for multiple detectors in separate images
        if self.is_multidetector:
            if np.isscalar(data[0]):
                # Single value per detector, so just repeat it.
                return np.repeat(data, np.prod(self.shape[1:])).reshape(self.shape)
            # Must be defining the per-amplifier value
            if self.amp_img is None:
                raise PypeItError(f'To remap detector {attr}, object must have amp_img defined.')
            out = np.zeros(self.shape, dtype=type(data[0][0]))
            for i in range(self.detector.ndet):
                for j in range(len(data[i])):
                    out[i,self.amp_img[i] == j+1] = data[i][j]
            return out

        # Object holds data for multiple detectors that have been mosaiced into
        # a single image
        if self.is_mosaic:
            # Check for amplifier dependent output before entering loop
            if not np.isscalar(data[0]) and self.amp_img is None:
                # Must be defining the per-amplifier value
                raise PypeItError(f'To remap detector {attr}, object must have amp_img defined.')
            # Get the output type
            otype = type(data[0]) if np.isscalar(data[0]) else type(data[0][0])
            # Fill the array
            out = np.zeros(self.shape, dtype=otype)
            for i in range(self.detector.ndet):
                indx = self.det_img == self.detector.detectors[i].det
                if np.isscalar(data[i]):
                    out[indx] = data[i]
                    continue
                # Must be defining the per-amplifier value
                for j in range(len(data[i])):
                    out[indx & (self.amp_img == j+1)] = data[i][j]
            return out

        # Should not get here
        raise PypeItError('CODING ERROR: Bad logic in map_detector_value.')

    def build_mask(self, saturation=None, mincounts=None, slitmask=None, from_scratch=True):
        """
        Construct the bit value mask used during extraction.

        .. warning::

            By default, this **erases** any existing mask and starts from
            scratch!  See ``from_scratch``.

        The mask bit keys are defined by
        :class:`~pypeit.images.imagebitmask.ImageBitMask`.  Assuming an instance
        of :class:`~pypeit.images.pypeitimage.PypeItImage` called ``img``, any
        pixel with ``img.fullmask.mask == 0`` is valid, otherwise the pixel has been
        masked.  To determine why a given pixel has been masked (see
        also :func:`~pypeit.images.pypeitimage.PypeItImage.select_flag`):

        .. code-block:: python

            reasons = img.fullmask.flagged_bits([0,0])

        To get all the pixel masked for a specific set of reasons, e.g.:

        .. code-block:: python

            has_cr = img.select_flag(flag='CR')
            is_saturated = img.select_flag(flag='SATURATION')

        Args:
            saturation (:obj:`float`, :obj:`str`, `numpy.ndarray`_, optional):
                Saturation limit (i.e., maximum allowed value).  Any value above
                this is flagged with the SATURATION bit.  Units must match the
                image.  Can be a single float to use for all pixels or a
                `numpy.ndarray`_ for a pixel-dependent value (e.g., for an image
                mosaic); if the latter, the shape must match :attr:`shape`.  Can
                also be a string, but, if so, the string must be ``'default'``,
                and that means the saturation limit is set by :attr:`detector`.
                The tabulated saturation limit is assumed to be in ADU/DN, which
                will be converted to counts if :attr:`units` is `'e-'`, and the
                value used for the saturation includes the detector
                non-linearity threshold; see
                :func:`~pypeit.images.detector_container.DetectorContainer.nonlinear_counts`.
                If :attr:`units` is neither `'e-'` nor `'ADU'` (e.g., for
                flux-calibrated images), the image is not in detector counts,
                and the default saturation limit is not applied.  If None,
                pixels are not flagged for saturation.
            mincounts (:obj:`float`, :obj:`str`, `numpy.ndarray`_, optional):
                The minimum valid value; units must match the image.  Any value
                below this is flagged with the MINCOUNTS bit.  Can be a single
                float to use for all pixels or a `numpy.ndarray`_ for a
                pixel-dependent value (e.g., for an image mosaic); if the
                latter, the shape must match :attr:`shape`.  Can also be a
                string, but, if so, the string must be ``'default'``, and that
                means the minimum count threshold is set by :attr:`detector`.
                The tabulated minimum counts is assumed to be in e-, which will
                be converted to ADU/DN if :attr:`units` is `'ADU'`.  As for the
                saturation, the default minimum counts is not applied if
                :attr:`units` is neither `'e-'` nor `'ADU'`.  If None, pixels
                are not flagged for a minimum value.
            slitmask (`numpy.ndarray`_, optional):
                Slit mask image.  Pixels not in a slit are flagged with the
                OFFSLITS bit; see :func:`update_mask_slitmask`.
            from_scratch (:obj:`bool`, optional):
                Build the mask from scratch.  That is, if :attr:`fullmask`
                already exists, all bits are turned off except for BPM, CR, and
                IS_NAN.  IS_NAN is retained because it can flag pixels with
                undefined (non-finite) *raw* values that have since been
                replaced with a finite placeholder; see
                :class:`~pypeit.images.rawimage.RawImage`.
        """
        # Check input
        if saturation is not None and isinstance(saturation, np.ndarray) \
                and saturation.shape != self.shape:
            raise PypeItError('Saturation array must have the same shape as the image.')
        if mincounts is not None and isinstance(mincounts, np.ndarray) \
                and mincounts.shape != self.shape:
            raise PypeItError('Minimum counts array must have the same shape as the image.')

        # The default saturation and minimum counts are tabulated in detector
        # counts, so they can only be applied to images in detector counts
        detector_units = self.units in ['e-', 'ADU']

        # Setup the saturation level
        if isinstance(saturation, str):
            if saturation != 'default':
                raise PypeItError(f'Unknown saturation string: {saturation}')
            if detector_units:
                _saturation = self.map_detector_value('saturation') \
                                * self.map_detector_value('nonlinear')
                if self.units == 'e-':
                    _saturation *= self.map_detector_value('gain')
            else:
                log.info(
                    f'The image is in {self.units}, not in detector counts; the default '
                    'saturation limit is not applied.'
                )
                _saturation = None
        else:
            _saturation = saturation

        # Setup the minimum counts level
        if isinstance(mincounts, str):
            if mincounts != 'default':
                raise PypeItError(f'Unknown mincounts string: {mincounts}')
            if detector_units:
                _mincounts = self.map_detector_value('mincounts')
                if self.units == 'ADU':
                    _mincounts /= self.map_detector_value('gain')
            else:
                log.info(
                    f'The image is in {self.units}, not in detector counts; the default '
                    'minimum counts is not applied.'
                )
                _mincounts = None
        else:
            _mincounts = mincounts

        if from_scratch:
            # Save the existing BPM, CR, and IS_NAN masks
            bpm = self.fullmask.flagged('BPM')
            cr = self.fullmask.flagged('CR')
            is_nan = self.fullmask.flagged('IS_NAN')
            # Re-initialize the fullmask (erases all existing masks)
            self.reinit_mask()
            # Recover the BPM, CR, and IS_NAN masks
            self.update_mask('BPM', indx=bpm)
            self.update_mask('CR', indx=cr)
            self.update_mask('IS_NAN', indx=is_nan)

        # Saturated pixels
        if _saturation is not None:
            self.update_mask('SATURATION', indx=self.image>=_saturation)

        # Minimum counts
        if _mincounts is not None:
            self.update_mask('MINCOUNTS', indx=self.image<=_mincounts)

        # Undefined counts
        self.update_mask('IS_NAN', indx=np.logical_not(np.isfinite(self.image)))

        if self.ivar is not None:
            # Bad inverse variance values
            self.update_mask('IVAR0', indx=np.logical_not(self.ivar > 0.0))
            # Undefined inverse variances
            self.update_mask('IVAR_NAN', indx=np.logical_not(np.isfinite(self.ivar)))

        if slitmask is not None:
            self.update_mask_slitmask(slitmask)

    def update_mask_slitmask(self, slitmask):
        """
        Update a mask using the slitmask

        Args:
            slitmask (`numpy.ndarray`_):
                Slitmask with -1 values pixels *not* in a slit

        """
        if slitmask.shape != self.shape:
            raise PypeItError('Slit mask image must have the same shape as data image.')
        # Pixels excluded from any slit.
        self.update_mask('OFFSLITS', action='turn_off')
        self.update_mask('OFFSLITS', indx=slitmask==-1)

    def update_mask_cr(self, crmask_new):
        """
        Update the mask bits for cosmic rays

        The original are turned off and the new
        ones are turned on.

        Args:
            crmask_new (`numpy.ndarray`_):
                New CR mask
        """
        self.update_mask('CR', action='turn_off')
        self.update_mask('CR', indx=crmask_new.astype(bool))

    def update_mask(self, flag, indx=None, action='turn_on'):
        """
        Update :attr:`fullmask` by operating on the bits for the provided (list
        of) flags.

        This method alters :attr:`fullmask` in-place.

        Args:
            flag (:obj:`str`, array-like):
                One or more flags to turn on for the selected pixels.
            indx (:obj:`tuple`, :obj:`slice`, `numpy.ndarray`_, optional):
                Object used to select elements of the mask array to at which to
                toggle the provided bit flags.  I.e., for the internal
                :attr:`fullmask`, ``fullmask.mask[indx]`` must be a valid (fancy
                indexing) operation.  If None, the action is performed for the
                full mask!
            action (:obj:`str`, optional):
                The action to perform.  Must be ``'turn_on'`` or ``'turn_off'``.
        """
        if action not in ['turn_on', 'turn_off']:
            raise PypeItError(f'{action} is not a known bit action!')
        if indx is None:
            getattr(self.fullmask, action)(flag)
        getattr(self.fullmask, action)(flag, select=indx)

    def reinit_mask(self):
        """
        Reset the mask; :attr:`fullmask` is reset to be 0 everywhere.
        """
        self.fullmask = ImageBitMaskArray(self.image.shape)

    def select_flag(self, flag=None, invert=False):
        """
        Return a boolean array that selects pixels masked with the specified
        bits in :attr:`fullmask`.

        For example, to create a bad-pixel mask based on which pixels have
        cosmic-ray detections, run:

        .. code-block:: python

            cr_bpm = self.select_flag(flag='CR')

        Or, to create a good-pixel mask for all pixels that are not flagged for
        any reason, run:

        .. code-block:: python

            gpm = self.select_flag(invert=True)

        Args:
            flag (:obj:`str`, array-like, optional):
                One or more flags to select when returning the boolean mask.  If
                None, pixels flagged for *any* reason are returned as True.
            invert (:obj:`bool`, optional):
                If False, the return mask is True for masked pixels, False for
                good pixels (i.e., a bad-pixel mask).  If True, invert the sense
                of the mask (i.e., create a good-pixel mask, True for good
                pixels, False for bad pixels).
    
        Returns:
            `numpy.ndarray`_: Boolean array where pixels with the selected bits
            flagged are returned as True (if ``invert`` is False); i.e., this is
            a boolean bad-pixel mask (or a good-pixel mask when ``invert`` is
            True).  If ``flag`` is not provided, pixels flagged for any reason
            are returned as True.
        """
        return self.fullmask.flagged(flag=flag, invert=invert)

    def __sub__(self, other):
        return self.sub(other)

    def sub(self, other):
        """
        Subtract this PypeItImage from another.
        
        The following operations are performed:

            - the image data is subtracted (images must have the same shape)
            - the inverse variance (:attr:`ivar`) is propagated
            - the number of images is combined (:attr:`nimg`)
            - the RN2 (:attr:`rn2img`) is propagated
            - the base variance (:attr:`base_var`) is propagated
            - the image scaling (:attr:`img_scale`) is averaged
            - the bit mask (:attr:`fullmask`) is joined (using an or operation)
            - if it's the same for both images, the spectrograph name
              (:attr:`PYP_SPEC`) is propagated
            - if it's the same for both images, the images units (:attr:`units`)
              is propagated
            - if both images provide source file names, the file lists are
              concatenated
            - the detector from the first image (``self``) is used for the
              returned image and the detector for the ``other`` image is
              *ignored*
            - the processing steps and raw headers from the first image are
              propagated
            - if the spatial flexure is defined for the first image, it is
              propagated regardless of the value for the 2nd image.  If it is
              also defined for the 2nd image and the flexure is different from
              the first image, a warning is issued.  If the flexure is only
              defined for the 2nd image, it is ignored.

        Args:
            other (:class:`~pypeit.images.pypeitimage.PypeItImage`):
                The image to subtract

        Returns:
            :class:`~pypeit.images.pypeitimage.PypeItImage`: The result of
            subtracting ``other`` from this image.
        """
        if not isinstance(other, PypeItImage):
            raise PypeItError('Image to subtract must be of type PypeItImage.')

        # Subtract the image
        newimg = self.image - other.image

        # Propagate the variance, if available
        if self.ivar is not None or other.ivar is not None:
            new_ivar = np.zeros(newimg.shape) if self.ivar is None else utils.inverse(self.ivar)
            if other.ivar is not None:
                new_ivar += utils.inverse(other.ivar)
            new_ivar = utils.inverse(new_ivar)
        else:
            new_ivar = None

        # Only create a new nimg if it's present in *both* images
        new_nimg = self.nimg + other.nimg if self.nimg is not None and other.nimg is not None \
                        else None

        # RN2
        if self.rn2img is not None or other.rn2img is not None:
            new_rn2 = np.zeros(newimg.shape) if self.rn2img is None else self.rn2img
            if other.rn2img is not None:
                new_rn2 += other.rn2img
        else:
            new_rn2 = None

        # Base variance (for the noise modeling, it's more important that this
        # is propagated compared to rn2)
        if self.base_var is not None or other.base_var is not None:
            new_base = np.zeros(newimg.shape) if self.base_var is None else self.base_var
            if other.base_var is not None:
                new_base += other.base_var
        else:
            new_base = None

        # Image scaling
        # TODO: This is bogus.  Maybe we should just set this to 1?  Either way,
        # trying to model the noise using our current approach won't be
        # mathematically correct for two subtracted images.  This will be worse
        # for more significant scaling.
        if self.img_scale is not None or other.img_scale is not None:
            new_img_scale = np.ones(newimg.shape) if self.img_scale is None else self.img_scale
            if other.img_scale is not None:
                new_img_scale = (new_img_scale + other.img_scale) / 2
        else:
            new_img_scale = None

        # Mask
        if self.fullmask is not None or other.fullmask is not None:
            new_fullmask = ImageBitMaskArray(newimg.shape) if self.fullmask is None \
                                else self.fullmask
            if other.fullmask is not None:
                new_fullmask |= other.fullmask
        else:
            new_fullmask = None

        # PYP_SPEC
        # TODO: Instead raise an error if they're not the same
        new_spec = self.PYP_SPEC if self.PYP_SPEC == other.PYP_SPEC else None

        # units
        # TODO: Instead raise an error if they're not the same
        new_units = self.units if self.units == other.units else None

        # Spatial flexure
        spat_flexure = self.spat_flexure
        if other.spat_flexure is not None and spat_flexure is not None \
                and other.spat_flexure != spat_flexure:
            log.warning(f'Spatial flexure different for images being subtracted ({spat_flexure} '
                      f'vs. {other.spat_flexure}).  Adopting {np.max(np.abs([spat_flexure, other.spat_flexure]))}.')

        # Create a copy of the detector, if it is defined, to be used when
        # creating the new pypeit image below
        _detector = None if self.detector is None else self.detector.copy()

        # Create the new image.
        new_pypeitImage = PypeItImage(newimg, ivar=new_ivar, nimg=new_nimg, rn2img=new_rn2,
                                      base_var=new_base, img_scale=new_img_scale,
                                      fullmask=new_fullmask, detector=_detector,
                                      spat_flexure=spat_flexure, PYP_SPEC=new_spec,
                                      units=new_units)

        # Files
        if self.files is not None and other.files is not None:
            new_pypeitImage.files = self.files + other.files

        new_pypeitImage.process_steps = None if self.process_steps is None \
            else self.process_steps.copy()
        new_pypeitImage.rawheadlist = self.rawheadlist

        # Return the result using the `from_pypeitimage` instantiation method to
        # ensure the type of the output image is identical to the type of self.
        # It does not matter whether it's done here or above when instantiating
        # new_pypeitimage.  Both properly propagate the `files` attribute.
        return self.__class__.from_pypeitimage(new_pypeitImage)

    def show(self):
        """
        Show the image in a ginga viewer.
        """
        display.show_image(self.image, chname='image')

    def __repr__(self):
        repr = '<{:s}: '.format(self.__class__.__name__)
        # Image
        rdict = {}
        for attr in self.datamodel.keys():
            if hasattr(self, attr) and getattr(self, attr) is not None:
                rdict[attr] = True
            else:
                rdict[attr] = False
        repr += ' images={}'.format(rdict)
        repr = repr + '>'
        return repr

    def _primary_header(self, hdr=None):
        """Include the image units in primary and downstream headers."""
        _hdr = super()._primary_header(hdr=hdr)
        _hdr['BUNIT'] = ('electron' if self.units == 'e-' else self.units,
                         'Units of the processed image')
        return _hdr

    def _base_header(self, hdr=None):
        """
        Build the generic header written to all PypeIt images.

        Args:
            hdr (`astropy.io.fits.Header`, optional):
                Header object to update.  The object is modified in-place and
                also returned. If None, an empty header is instantiated, edited,
                and returned.

        Returns:
            `astropy.io.fits.Header`_: The initialized (or edited) fits header.
        """
        # Standard init
        _hdr = super()._base_header(hdr=hdr)

        #   - List the completed steps
        if self.process_steps is not None:
            _hdr['STEPS'] = (','.join(self.process_steps), 'Completed reduction steps')
        #   - Provide the file names
        if self.files is not None:
            nfiles = len(self.files)
            ndig = int(np.log10(nfiles)) + 1
            for i in range(nfiles):
                _hdr['F{0}'.format(i + 1).zfill(ndig)] \
                        = (self.files[i], 'PypeIt: Processed raw file')
        # Return
        return _hdr


class PypeItCalibrationImage(PypeItImage, CalibFrame):
    """
    Abstract base class used with PypeIt calibration images.
    
    This class inherits the core datamodel attributes and functionality from
    :class:`PypeItImage`, including the version number, but uses the naming
    conventions driven by :class:`~pypeit.calibframe.CalibFrame`.  Some
    more-specific inheritance notes:

        - Inheritance order matters!  The order must be :class:`PypeItImage`,
          then :class:`~pypeit.calibframe.CalibFrame` to ensure the correct
          method resolution order.

        - The datamodel version is inherited from :class:`PypeItImage`.

        - There is no need to combine the datamodels because ``PYP_SPEC`` is
          already part of :class:`PypeItImage`.

        - The ``__init__`` function is inherited from :class:`PypeItImage`.

        - The ``_bundle`` method is inherited from :class:`PypeItImage`; the
          ``to_file`` method is inherited from
          :class:`~pypeit.calibframe.CalibFrame`; ``from_hdu`` is specific to
          this class because we need to combine the :class:`PypeItImage` and
          :class:`~pypeit.calibframe.CalibFrame` functionality; all other IO
          methods are inherited directly from
          :class:`~pypeit.datamodel.DataContainer`.

    """

    internals = PypeItImage.internals + CalibFrame.internals
    """
    Combines internals from both base classes.
    """
    
    @classmethod
    def from_hdu(cls, hdu, chk_version=True, hdu_prefix=None, **kwargs):
        """
        Instantiate the object from an HDU extension.

        This uses the :func:`PypeItImage.from_hdu` method, and then parses the
        necessary :class:`~pypeit.calibframe.CalibFrame`-specific attributes
        from one of the relevant headers.

        Args:
            hdu (`astropy.io.fits.HDUList`_, `astropy.io.fits.ImageHDU`_, `astropy.io.fits.BinTableHDU`_):
                The HDU(s) with the data to use for instantiation.
            chk_version (:obj:`bool`, optional):
                If True, raise an error if the datamodel version or
                type check failed. If False, throw a warning only.
            hdu_prefix (:obj:`str`, optional):
                Only parse HDUs with extension names matched to this prefix. If
                None, :attr:`hdu_prefix` is used. If the latter is also None, no
                prefix is expected.
            **kwargs:
                Passed directly to :func:`~pypeit.datamodel.DataContainer._parse`.
        """
        # NOTE: Python method resolution order dictates that this call uses the
        # PypeItImage method.
        self = super().from_hdu(hdu, chk_version=chk_version, hdu_prefix=hdu_prefix, **kwargs)

        if isinstance(hdu, fits.HDUList):
            # Find a header with the correct datamodel class
            hdr_to_parse = None
            for h in hdu:
                if 'DMODCLS' in h.header and h.header['DMODCLS'] == cls.__name__:
                    hdr_to_parse = h.header
                    break
            if hdr_to_parse is None:
                raise PypeItError('Provided HDUList does not have any HDUs constructed by the correct '
                           f'datamodel class, {cls.__name__}.')
        else:
            hdr_to_parse = hdu.header
        self.calib_keys_from_header(hdr_to_parse)
        return self

    @classmethod
    def from_pypeitimage(cls, pypeitImage, calib_dir=None, setup=None, calib_id=None,
                         detname=None, slit_name=None):
        """
        Instantiate the object from an existing :class:`PypeItImage`.

        This allows for the general construction of a :class:`PypeItImage` that
        can then be subsequently decorated by an appropriate type with default
        attributes.  See, e.g., :class:`~pypeit.images.buildimage.ArcImage`.

        .. note::

            - This is *not* a deep copy.

            - To appropriately set the relevant
              :class:`~pypeit.calibframe.CalibFrame` internals, **all** of the
              optional arguments must be provided.

        Args:
            pypeitImage (:class:`PypeItImage`):
                The input image to convert into the appropriate type.
            calib_dir (:obj:`str`, `Path`_, optional):
                Output directory for the processed calibration frames
            setup (:obj:`str`, optional):
                The string identifier for the instrument setup/configuration;
                see :func:`~pypeit.metadata.PypeItMetaData.unique_configurations`.
            calib_id (:obj:`str`, :obj:`list`, :obj:`int`):
                Identifiers for one or more calibration groups for this
                calibration frame.  See
                :func:`~pypeit.calibframe.CalibFrame.ingest_calib_id`.
            detname (:obj:`str`):
                The identifier used for the detector or detector mosaic for the
                relevant instrument; see
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.get_det_name`.
            slit_name (:obj:`str`, optional):
                Name of the slit for calibrations produced one slit at a time
                (e.g., JWST/NIRSpec).  See
                :func:`~pypeit.calibframe.CalibFrame.construct_calib_key`.

        Returns:
            :class:`PypeItImage`: Image with the appropriate type and
            :class:`~pypeit.calibframe.CalibFrame` internals.
        """
        # Instantiate from a PypeItImage
        self = super().from_pypeitimage(pypeitImage)
        if None in [calib_dir, setup, calib_id, detname]:
            return self
        # Set the output paths
        self.set_paths(calib_dir, setup, calib_id, detname, slit_name=slit_name)
        # Done
        return self

    def _base_header(self, hdr=None):
        """
        Override the base class functions to combine the operations of both base
        classes.
        """
        return CalibFrame._base_header(self, hdr=PypeItImage._base_header(self, hdr=hdr))

    def sub(self, other):
        """
        Over-ride subtraction function from :class:`PypeItImage` to ensure that
        the internals are propagated.
        """
        result = super().sub(other)
        result.copy_calib_internals(self)
        return result

