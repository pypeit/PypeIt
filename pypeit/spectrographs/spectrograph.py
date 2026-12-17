"""
Defines the abstract :class:`~pypeit.spectrographs.spectrograph.Spectrograph`
class, which is the parent class for all instruments served by PypeIt.

The key functionality of this base class and its derived classes are to
provide instrument-specific:

    - file I/O routines
    - detector properties (see
      :class:`~pypeit.images.detector_container.DetectorContainer`)
    - telescope properties (see :class:`~pypeit.par.pypeitpar.TelescopePar`)
    - fits header keywords that are collated and injested into a metadata
      table that it uses throughout the reduction (see
      :class:`~pypeit.metadata.PypeItMetaData`)
    - header keyword values to check to confirm a fits file has been taken
      with the selected instrument
    - default methods for automatically determining the type of each exposure
      that PypeIt was asked to reduce
    - header keywords to use when matching calibration frames to science
      frames
    - methods used to generate and/or read bad-pixel masks for an exposure
    - default parameters for the reduction algorithms
    - methods to access an archival sky spectrum

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""

from abc import ABCMeta
from pathlib import Path
import ast

from IPython import embed

import numpy as np
from astropy.io import fits
from astropy.table import Table

from pypeit import log
from pypeit import PypeItError
from pypeit import io
from pypeit.core import parse
from pypeit.core import procimg
from pypeit.core import meta
from pypeit.core import standard
from pypeit.core.atmextinction import AtmosphericExtinction
from pypeit.par import parset
from pypeit.par import pypeitpar
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.mosaic import Mosaic


# TODO: Create an EchelleSpectrograph derived class that holds all of
# the echelle specific methods.

class Spectrograph:
    """
    Abstract base class for all instrument-specific behavior in PypeIt.

    Attributes:
        dispname (:obj:`str`):
            Name of the dispersing element.
        rawdatasec_img (`numpy.ndarray`_):
            An image identifying the amplifier that reads each detector
            pixel.
        oscansec_img (`numpy.ndarray`_):
            An image identifying the amplifier that reads each detector
            pixel
        slitmask (:class:`~pypeit.spectrographs.slitmask.SlitMask`):
            Provides slit and object coordinate data for an
            observation. Not necessarily populated for all
            spectrograph instantiations.
        primary_hdrext (:obj:`int`):
            0-indexed number of the extension in the raw frames with the
            primary header data.
        meta (:obj:`dict`):
            Instrument-specific metadata model, linking header information to
            metadata elements required by PypeIt.
    """
    __metaclass__ = ABCMeta

    ndet = None
    """
    Number of detectors for this instrument.
    """

    name = None
    """
    The name of the spectrograph. See :ref:`instruments` for the currently
    supported spectrographs.
    """

    telescope = None
    """
    Instance of :class:`~pypeit.par.pypeitpar.TelescopePar` providing
    telescope-specific metadata.
    """

    camera = None
    """
    Name of the spectrograph camera or arm.
    This is used by specdb, so use that naming convention
    """

    url = None
    """
    Reference url
    """

    header_name = None
    """
    Name of the spectrograph camera or arm from the Header.
    Usually the INSTRUME card.
    """

    pypeline = 'MultiSlit'
    """
    String used to select the general pipeline approach for this
    spectrograph.
    """

    ech_fixed_format = None
    """
    If an echelle spectrograph, this will be set to a boolean indicating whether it is a fixed format or tiltable 
    echelle. 
    """

    supported = False
    """
    Flag that PypeIt code base has been sufficiently tested with data
    from this spectrograph that it is officially supported by the development
    team.
    """

    ql_supported = False
    """
    Flag that PypeIt code base has been sufficiently tested with data
    from this spectrograph in quicklook mode
    that it is officially supported by the development team.
    """


    comment = None
    """
    A brief comment or description regarding PypeIt usage with this
    spectrograph.
    """

    meta_data_model = meta.get_meta_data_model()
    """
    Metadata model that is generic to all spectrographs.
    """

    allowed_extensions = ['.fits', '.fits.gz']
    """
    Defines the allowed extensions for the input fits files.
    """

    is_up_the_ramp = False
    """
    Flag that this spectrograph is read out up-the-ramp.  False on the base
    class; spectrographs read out up-the-ramp set it True by mixing in
    :class:`~pypeit.spectrographs.ramp_spectrograph.RampSpectrograph`, which
    supplies the ramp-fitting implementation.  ``pypeit_fit_ramp`` and the
    reduction use this flag to detect ramp support.
    """

    def __init__(self):
        self.dispname = None
        self.rawdatasec_img = None
        self.oscansec_img = None
        self.slitmask = None

        # Extension with the primary header data
        self.primary_hdrext = 0

        # Generate and check the instrument-specific metadata definition
        self.init_meta()
        self.validate_metadata()
        if self.pypeline == 'Echelle' and self.ech_fixed_format is None:
            raise PypeItError('ech_fixed_format must be set for echelle spectrographs')

        # TODO: Is there a better way to do this?
        # Validate the instance by checking that the class has defined the
        # number of detectors
        assert self.ndet > 0

        # TODO: Add a call to _check_telescope here?

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = pypeitpar.PypeItPar()
        par['rdx']['spectrograph'] = cls.name
        if cls.pypeline == 'SlicerIFU':
            # Place the slit edges at the steepest flux gradient, so that the
            # spatial flexure (measured with the edge-based methods) is relative
            # to the steepest gradient (the slits are not tweaked)
            par['calibrations']['slitedges']['refine_edges'] = True
        return par

    def config_specific_par(
            self,
            inp:str|list|Path|fits.Header|Table,
            inp_par:parset.ParSet|None=None
        ) -> parset.ParSet:
        """
        Modify the PypeIt parameters to hard-wired values used for
        specific instrument configurations.

        This method performs a check that ``inp`` is not ``None``.

        This method may be called with either a row from the metadata table
        (sent as a single-row Table, usually from the PypeIt Reduction File)
        or a filename/Header (used in certain scripts to populate configuration
        parameters).  The boilerplate below should be included at the start of
        all subclassing spectrograph class methods:

        ::

            # Start with instrument-wide parameters
            par = super().config_specific_par(inp, inp_par=inp_par)

            # Adjust parameters based on settings used
            grating = self.get_meta_value(inp, 'dispname')
            binning = self.get_meta_value(inp, 'binning')

        where the specific metadata keys are those needed by the specific
        instantiation of this method (``grating`` and ``binning`` used here as
        examples only).

        Args:
            inp (:obj:`str`, :obj:`list`, `Path`_, `astropy.io.fits.Header`_, `astropy.table.Table`_):
                Input filename, an `astropy.io.fits.Header`_ object, or a list
                of `astropy.io.fits.Header`_ objects.  Or a row from the
                metadata table.
            inp_par (:class:`~pypeit.par.parset.ParSet`, optional):
                Parameter set used for the full run of PypeIt.  If None,
                use :func:`default_pypeit_par`.

        Returns:
            :class:`~pypeit.par.parset.ParSet`: The PypeIt parameter set
            adjusted for configuration specific parameter values.
        """
        if inp is None:
            raise PypeItError("You have not included a standard or science file in your PypeIt file to determine the configuration")
        return self.__class__.default_pypeit_par() if inp_par is None else inp_par

    def update_edgetracepar(self, par):
        """
        This method is used in :func:`pypeit.edgetrace.EdgeTraceSet.maskdesign_matching`
        to update EdgeTraceSet parameters when the slitmask design matching is not feasible
        because too few slits are present in the detector.

        **This method is not defined for all spectrographs.**

        Args:
            par (:class:`pypeit.par.pypeitpar.EdgeTracePar`):
                The parameters used to guide slit tracing.

        Returns:
            :class:`pypeit.par.pypeitpar.EdgeTracePar`
            The modified parameters used to guide slit tracing.
        """

        return par

    # TODO: Include a script in doc/ that will automatically document the
    # parameters set here.
    @staticmethod
    def ql_par():
        """
        Return the list of parameters specific to quick-look reduction of
        science frames for this spectrograph.

        The following parameters are set by default for any spectrograph.
        Derived classes may override this function.

        Returns:
            :obj:`dict`: Dictionary with a form that matches
            :class:`~pypeit.par.pypeitpar.PypeItPar` with the parameters to be
            set.
        """
        return dict(
            # Calibration + misc
            rdx = dict(
                ignore_bad_headers = True
            ),
            baseprocess = dict(
                use_biasimage = False
            ),
            calibrations = dict(
                # This allows for science frames only and "cooked" calibrations
                raise_chk_error = False,
                flatfield = dict(
                    saturated_slits = 'mask'
                )
            ),
            scienceframe = dict(
                process = dict(
                    mask_cr = False
                )
            ),
            # Reduction parameters
            reduce = dict(
                extraction = dict(
                    skip_optimal = True
                ),
                findobj = dict(
                    skip_second_find = True
                )
            )
        )
    
    @classmethod
    def find_raw_files(cls, root, extension=None):
        """
        Find raw observations for this spectrograph in the provided directory.

        This is a wrapper for :func:`~pypeit.io.files_from_extension` that
        handles the restrictions of the file extensions specific to this
        spectrograph.

        Args:
            root (:obj:`str`, `Path`_, :obj:`list`):
                One or more paths to search for files, which may or may not include
                the prefix of the files to search for.  For string input, this can
                be the directory ``'/path/to/files/'`` or the directory plus the
                file prefix ``'/path/to/files/prefix'``, which yeilds the search
                strings ``'/path/to/files/*fits'`` or
                ``'/path/to/files/prefix*fits'``, respectively.  For a list input,
                this can use wildcards for multiple directories.
            extension (:obj:`str`, :obj:`list`, optional):
                One or more file extensions to search on.  If None, uses
                :attr:`allowed_extensions`.  Otherwise, this *must* be a subset
                of the allowed extensions for the selected spectrograph.

        Returns:
            :obj:`list`: List of `Path`_ objects with the full path to the set of
            unique raw data filenames that match the provided criteria search
            strings.
        """
        if extension is None:
            _ext = cls.allowed_extensions
        else:
            _ext = [extension] if isinstance(extension, str) else extension
            _ext = [e for e in _ext if e in cls.allowed_extensions]
            if len(_ext) == 0:
                raise PypeItError(f'{extension} is not or does not include allowed extensions for '
                           f'{cls.name}; choose from {cls.allowed_extensions}.')
        return io.files_from_extension(root, extension=_ext)

    def _check_extensions(self, filename):
        """
        Check if this filename has an allowed extension

        Args:
            filename (:obj:`str`, `Path`_):
                Input raw fits filename
        """
        if self.allowed_extensions is not None:
            _filename = Path(filename).absolute()
            # Perform the extensions check
            if not any([_filename.name.endswith(ext) for ext in self.allowed_extensions]):
                raise PypeItError(f'The input file ({_filename.name}) does not have a recognized '
                           f'extension.  The allowed extensions for '
                           f'{self.name} include {",".join(self.allowed_extensions)}.')

    def _check_telescope(self):
        """Check the derived class has properly defined the telescope."""
        if self.telescope is None:
            raise ValueError('Must define the telescope used to take the observations.')
        if not isinstance(self.telescope, pypeitpar.TelescopePar):
                raise TypeError('Telescope parameters must be one of those specified in'
                                'pypeit.telescopes.')

    def check_spectrograph(self, filename):
        """
        Check that the selected spectrograph is the correct one for the input data.
        NOTE: Not defined for all the spectrographs.

        Args:
            filename (:obj:`str`): File to use when determining if the input spectrograph is the correct one.

        """
        pass

    def raw_is_transposed(self, detector_par):
        """
        Check if raw image files are transposed with respect to the
        PypeIt convention.

        Indicates that reading raw files with `astropy.io.fits`_ yields an
        image with the spatial dimension along the first axis of the 2D
        array. This means that the image must be transposed to match the
        PypeIt convention of having the spectral dimension along the
        first axis.

        Args:
            detector_par (:class:`~pypeit.images.detector_container.DetectorContainer`):
                Detector-specific metadata.

        Returns:
            :obj:`bool`: Flag that transpose is required.
        """
        return detector_par['specaxis'] == 1

    # TODO: This circumvents all the infrastructure we have for pulling
    # metadata from headers. Why aren't we using self.meta and
    # self.get_meta_value? See pypeit.metadata.PypeItMetaData._build()
    def parse_spec_header(self, header):
        """
        Parses an input header for key spectrograph items.

        Args:
            header (`astropy.io.fits.Header`_):
                Fits header read from a file.

        Returns:
            :obj:`dict`: Dictionary with the metadata read from ``header``.
        """
        spec_dict = {}
        # The keys in spec_dict should be the CORE metadata,
        #   spectrograph CONFIGURATION KEYS, and the FILENAME
        core_meta_keys = list(meta.define_core_meta().keys())
        core_meta_keys += self.configuration_keys()
        core_meta_keys += ['filename']
        for key in core_meta_keys:
            if key.upper() in header.keys():
                spec_dict[key.upper()] = header[key.upper()]
        # Return
        return spec_dict

    def subheader_for_spec(self, row_fitstbl, raw_header, extra_header_cards=None,
                           allow_missing=False):
        """
        Generate a dict that will be added to the Header of spectra files
        generated by PypeIt (e.g. :class:`~pypeit.specobjs.SpecObjs`).

        Args:
            row_fitstbl (dict-like):
                Typically an `astropy.table.Row`_ or
                `astropy.io.fits.Header`_ with keys defined by
                :func:`~pypeit.core.meta.define_core_meta`.
            raw_header (`astropy.io.fits.Header`_):
                Header that defines the instrument and detector, meaning that
                the header must contain the ``INSTRUME`` and ``DETECTOR``
                header cards. If provided, this must also contain the header
                cards provided by ``extra_header_cards``.
            extra_header_cards (:obj:`list`, optional):
                Additional header cards from ``raw_header`` to include in the
                output dictionary. Can be an empty list or None.
            allow_missing (:obj:`bool`, optional):
                Ignore any keywords returned by
                :func:`~pypeit.core.meta.define_core_meta` are not present in
                ``row_fitstbl``. Otherwise, raise ``PypeItError``.

        Returns:
            :obj:`dict`: Dictionary with data to include an output fits
            header file or table downstream.
        """
        subheader = {}

        core_meta = meta.define_core_meta()
        # Core Metadata Keys -- These must be present
        for key in core_meta.keys():
            try:
                subheader[key] = (row_fitstbl[key], core_meta[key]['comment'])
            except KeyError:
                if not allow_missing:
                    raise PypeItError(f"Core Meta Key: {key} not present in your fitstbl/Header")
        # Configuration Keys -- In addition to Core Meta,
        #   other Config-Specific values and keys listed in the PypeIt File;
        #   OPTIONAL
        for key in self.configuration_keys() + self.pypeit_file_keys():
            if key not in subheader:
                try:
                    subheader[key] = row_fitstbl[key]
                except KeyError:
                    # If configuration_key is not in row_fitstbl, warn but move on
                    log.warning(f"Configuration Key: {key} not present in your fitstbl/Header")
        # Add a few more
        for key in ['filename']:  # For fluxing
            subheader[key] = row_fitstbl[key]

        # The following are pulled from the original header, if available
        header_cards = ['INSTRUME', 'DETECTOR', 'DATE-OBS', 'BUNIT'] + self.raw_header_cards()
        if extra_header_cards is not None:
            header_cards += extra_header_cards  # For specDB and more
        for card in header_cards:
             if card in raw_header.keys():
                 subheader[card] = raw_header[card]  # Self-assigned instrument name

        # The following are added for SlicerIFU spectrographs, as they are
        #   needed by the coadd3d routine
        if self.pypeline in ["SlicerIFU", "Fiber"]:
            slicer_keys = [
                "slitwid", "airmass", "parangle", "pressure", "temperature", "humidity"
            ]
            for key in slicer_keys:
                if key not in subheader:
                    try:
                        subheader[key] = row_fitstbl[key]
                    except KeyError:
                        raise PypeItError(
                            f"Required SlicerIFU keyword {key} not present in your fitstbl/Header"
                        )

        # Specify which pipeline created this file
        subheader['PYPELINE'] = self.pypeline
        subheader['PYP_SPEC'] = (self.name, 'PypeIt: Spectrograph name')

        # Observatory and Header supplied Instrument
        subheader['TELESCOP'] = (self.telescope['name'], 'Telescope')
        subheader['LON-OBS'] = (self.telescope['longitude'], 'Telescope longitude')
        subheader['LAT-OBS'] = (self.telescope['latitude'], 'Telescope latitute')
        subheader['ALT-OBS'] = (self.telescope['elevation'], 'Telescope elevation')

        # Return
        return subheader

    def orient_image(self, detector_par, rawimage):
        """
        Orient the image into the PypeIt configuration: (spectral,
        spatial).

        Args:
            detector_par (:class:`pypeit.images.detector_container.DetectorContainer`):
                Detector metadata.
            rawimage (`numpy.ndarray`_):
                Image from the raw frame

        Returns:
            `numpy.ndarray`_: Re-oriented image.
        """
        image = rawimage.copy()
        # Transpose?
        if self.raw_is_transposed(detector_par):
            image = image.T
        # Flip spectral axis?
        if detector_par['specflip']:
            image = np.flip(image, axis=0)
        # Flip spatial axis?
        if detector_par['spatflip']:
            image = np.flip(image, axis=1)
        return image

    # TODO: JFH Are these bad pixel masks in the raw frame, or the
    # flipped/transposed pypeit frame?? KBW: Does the new description of
    # "shape" answer this? (JXP please check I edited this correctly).
    def empty_bpm(self, filename, det, shape=None):
        """
        Generate a generic (empty) bad-pixel mask.

        Even though they are both optional, either the precise shape for the
        image (``shape``) or an example file that can be read to get the
        shape (``filename``) *must* be provided. In the latter, the file is
        read, trimmed, and re-oriented to get the output shape. If both
        ``shape`` and ``filename`` are provided, ``shape`` is ignored.

        This is the generic function provided in the base class meaning that all
        pixels are returned as being valid/unmasked.

        Args:
            filename (:obj:`str`):
                An example file to use to get the image shape. Can be None,
                but ``shape`` must be provided, if so. Note the overhead of
                this function is large if you ``filename``. You're better off
                providing ``shape``, if you know it.
            det (:obj:`int`):
                1-indexed detector number to use when getting the image
                shape from the example file.
            shape (:obj:`tuple`, optional):
                Processed image shape. I.e., if the image for this instrument
                is re-oriented, trimmed, etc, this shape must be that of the
                re-oriented (trimmed, etc) image. This is required if
                ``filename`` is None, but ignored otherwise.

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set to 1 and
            an unmasked value set to 0. The shape of the returned image should
            be that of a trimmed and oriented PypeIt processed image. This
            function specifically is the generic method for the base class,
            meaning that all pixels are returned as unmasked (0s).
        """
        # TODO: I think shape should take precedence over filename, not the
        # other way around.  I.e., if we know the shape we want going in, why
        # are we still defaulting to reading, trimming, and re-orienting an
        # input image just to figure out that shape?

        # Load the raw frame
        if filename is None:
            _shape = shape
        else:
            detector_par, _,  _, _, rawdatasec_img, _ = self.get_rawimage(filename, det)
            # Trim + reorient
            trim = procimg.trim_frame(rawdatasec_img, rawdatasec_img < 1)
            orient = self.orient_image(detector_par, trim)#, det)
            _shape = orient.shape

        # Shape must be defined at this point.
        if _shape is None:
            raise PypeItError('Must specify shape if filename is None.')

        # Generate
        # TODO: Why isn't this a boolean array?
        return np.zeros(_shape, dtype=np.int8)

    def bpm_frombias(self, msbias, bpm_img, thresh=10.):
        """
        Generate a bad-pixel mask from a processed bias frame.

        Args:
            msbias (:class:`~pypeit.images.pypeitimage.PypeItImage`):
                Processed bias frame used to identify bad pixels.
            bpm_img (`numpy.ndarray`_):
                Zeroth-order bad pixel mask; i.e., generated using
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.empty_bpm`.
                **Must** be the same shape as ``msbias``.
            thresh (:obj:`float`, optional):
                The sigma threshold used to identify bad pixels.

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set to 1
            and an unmasked value set to 0. The shape of the returned image
            is the same as the provided ``msbias`` and ``bpm_img`` images.
        """
        # Check that the bias has the correct shape
        if msbias.image.shape != bpm_img.shape:
            raise PypeItError(f'Shape mismatch between processed bias {msbias.image.shape} and expected '
                       f'BPM {bpm_img.shape}.')
        # Setup
        nimg = 1 if bpm_img.ndim == 2 else bpm_img.shape[0]

        # NOTE: expand_dims does *not* copy the array, so we need to do so
        # explicitly here ...
        _bpm_img = np.expand_dims(bpm_img.copy(), 0) if nimg == 1 else bpm_img.copy()
        # ... but not here.  I.e., we don't want to change the input bpm_img,
        # and we only ever access the values of msbias.
        _bias = np.expand_dims(msbias.image, 0) if nimg == 1 else msbias.image

        # Treat each bias image separately
        for i in range(nimg):
            medval = np.median(_bias[i])
            madval = 1.4826 * np.median(np.absolute(_bias[i] - medval))
            _bpm_img[i,np.abs(_bias[i] - medval) > thresh * madval] = 1
        # Done
        return _bpm_img[0] if nimg == 1 else _bpm_img

    def bpm(self, filename, det, shape=None, msbias=None):
        """
        Generate a default bad-pixel mask.

        Args:
            filename (:obj:`str`):
                An example file to use to get the image shape.  Can be None.
            det (:obj:`int`, :obj:`tuple`):
                1-indexed detector(s) to read.  An image mosaic is selected
                using a :obj:`tuple` with the detectors in the mosaic, which
                must be one of the allowed mosaics returned by
                :func:`allowed_mosaics`.
            shape (:obj:`tuple`, optional):
                Processed image shape.  If ``filename`` is None, this *must* be
                provided; otherwise, this is ignored.
            msbias (:class:`~pypeit.images.pypeitimage.PypeItImage`, optional):
                Processed bias frame.  If provided, it is used by
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.bpm_frombias`
                to identify bad pixels.

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set to 1 and
            an unmasked value set to 0.
        """
        # Validate the entered (list of) detector(s)
        nimg, _det = self.validate_det(det)
        # If using a mosaic, the shape of *all* processed images must be
        # identical.  Therefore, we only need to generate the empty BPM for one
        # of the detectors, like so:
        bpm_img = self.empty_bpm(filename, _det[0], shape=shape)
        # Repeat it if necessary
        if nimg > 1:
            bpm_img = np.tile(bpm_img, (nimg,1,1))

        if msbias is None:
            # Not using bias to identify bad pixels, so we're done
            return bpm_img

        log.info(f'Generating a BPM using bias for det={_det} for {self.name}')
        return self.bpm_frombias(msbias, bpm_img)

    def list_detectors(self, mosaic=False):
        """
        List the *names* of the detectors in this spectrograph.

        This is primarily used :func:`~pypeit.slittrace.average_maskdef_offset`
        to measure the mean offset between the measured and expected slit
        locations.

        Detectors separated along the dispersion direction should be ordered
        along the first axis of the returned array.  For example, Keck/DEIMOS
        returns:

        .. code-block:: python

            dets = np.array([['DET01', 'DET02', 'DET03', 'DET04'],
                             ['DET05', 'DET06', 'DET07', 'DET08']])

        such that all the bluest detectors are in ``dets[0]``, and the slits
        found in detectors 1 and 5 are just from the blue and red counterparts
        of the same slit.

        Args:
            mosaic (:obj:`bool`, optional):
                Is this a mosaic reduction?
                It is used to determine how to list the detector, i.e., 'DET' or 'MSC'.

        Returns:
            `numpy.ndarray`_: The list of detectors in a `numpy.ndarray`_.  If
            the array is 2D, there are detectors separated along the dispersion
            axis.
        """
        if mosaic and len(self.allowed_mosaics) == 0:
            raise PypeItError(f'Spectrograph {self.name} does not have any defined detector mosaics.')
        dets = self.allowed_mosaics if mosaic else range(1,self.ndet+1)
        return np.array([self.get_det_name(det) for det in dets])

    def parse_raw_files(self, fitstbl, det=1, ftype=None):
        """
        Parse the list of raw files with given frame type and detector.
        This is spectrograph-specific, and it is not defined for all
        spectrographs. Therefore, this generic method
        returns the indices of all the files in the input table.

        Args:
            fitstbl (`astropy.table.Table`_):
                Table with metadata of the raw files to parse.
            det (:obj:`int`, optional):
                1-indexed detector number to parse.
            ftype (:obj:`str`, optional):
                Frame type to parse. If None, no frames are parsed
                and the indices of all frames are returned.

        Returns:
            `numpy.ndarray`_: The indices of the raw files in the fitstbl that are parsed.

        """

        return np.arange(len(fitstbl))

    def get_lamps(self, fitstbl):
        """
        Extract the list of arc lamps used from header.

        This method is not defined for all spectrographs. This base-class
        method raises an exception.
        """
        raise PypeItError('This spectrograph does not support the use of lamps list from header. '
                   'provide a list of lamps using the parameter `lamps` in WavelengthSolutionPar')

    def get_slitmask(self, filename, det:int=1):
        """
        Empty for base class.  See derived classes.
        """
        return None
    
    def get_atmospheric_extinction(self, extinct_file):
        """
        Return the atmospheric extinction model.

        Parameters
        ----------
        extinct_file : str
            Either (1) one of the extintion files provided by pypeit (see
            :ref:`extinction_correction`), (2) the path to a local file on disk,
            or (3) set ``extinct_file='closest'`` to have the code find the most
            relevant extinction data based on the longitude and latitude of the
            telescope.

        Returns
        -------
        :class:`~pypeit.core.atmextinction.AtmosphericExtinction`
            Class that provides the interface to the atmospheric extinction data.
        """
        if extinct_file == 'closest':
            # TODO: We shouldn't have to find the closest extinction data every
            # time.  The lon/lat of the telescopes are hard-coded, so we just
            # have a default extinct_file.
            return AtmosphericExtinction.from_coordinates(
                self.telescope['longitude'], self.telescope['latitude']
            )
        return AtmosphericExtinction.from_file(extinct_file)

    def mask_to_pixel_coordinates(self, x=None, y=None, wave=None, order=1, filename=None,
                                  corners=False):
        """
        Predict detector pixel coordinates for a given set of slit-mask
        coordinates.

        This method is not defined for all spectrographs. This base-class
        method raises an exception. This may be because ``use_maskdesign``
        has been set to True for a spectrograph that does not support it.
        """
        raise PypeItError('This spectrograph does not support the use of mask design. '
                   'Set `use_maskdesign=False`')

    def get_maskdef_slitedges(self, filename:str=None, det:1=None, debug:bool=None, 
                              binning:str=None, trc_path:str=None):
        """
        Provides the slit edges positions predicted by the slitmask design.

        This method is not defined for all spectrographs. This base-class
        method raises an exception. This may be because ``use_maskdesign``
        has been set to True for a spectrograph that does not support it.

        Parameters
        ---------- 
        filename : :obj:`str`, :obj:`list`, optional:
            Name of the file holding the mask design info or the maskfile and
            wcs_file in that order
        det : :obj:`int`, optional
            Detector number
        debug : :obj:`bool`, optional
            Flag to run in debugging mode
        trc_path : str, optional
            Path to the first trace file used to generate the trace flat
        binning : str, optional
            String with the comma-separated number of pixels binned in each
            dimension of the flat-field image.  Order must be spectral then
            spatial.

        Returns
        -------
        top_edges : :class:`numpy.ndarray`
            Predicted locations of the top edges of the slits in spatial pixel
            coordinates.
        bot_edges : :class:`numpy.ndarray`
            Predicted locations of the bottom edges of the slits in spatial pixel
            coordinates.
        sortindx : :class:`numpy.ndarray`
            Indices of the slits in the provided ``slitmask`` object that orders
            the slits from left to right, in the PypeIt orientation.
        slitmask : :class:`~pypeit.spectrographs.slitmask.SlitMask`
            Slit mask metadata read from the provided input file(s).
        """
        raise PypeItError('This spectrograph does not support the use of mask design. '
                   'Set `use_maskdesign=False`')

    def get_fiber_metadata(self, det, slit_spat_ids, slit_centers=None):
        """
        Return fiber identification metadata for a fiber-fed spectrograph.

        Spectrographs that use the ``Fiber`` pypeline should override this
        method to map detected slit/fiber positions to instrument-defined
        fiber identifiers (IDs, names, types, etc.).

        Parameters
        ----------
        det : :obj:`int`
            1-indexed detector number.
        slit_spat_ids : `numpy.ndarray`_
            Array of ``spat_id`` values for each detected slit/fiber,
            shape ``(nslits,)``.
        slit_centers : `numpy.ndarray`_, optional
            Float-valued slit center positions at the spectral midpoint.
            If provided, subclasses may use these for more accurate
            fiber matching than the integer ``slit_spat_ids``.

        Returns
        -------
        :obj:`dict` or None
            None if not implemented. Otherwise a dict with keys:

            - ``'fiber_id'``: `numpy.ndarray`_ of int, instrument fiber
              IDs for each slit. -1 for unmatched.
            - ``'fiber_name'``: `numpy.ndarray`_ of str, human-readable
              fiber names (e.g. ``'A42'``, ``'SKY6-1'``).
            - ``'fiber_type'``: `numpy.ndarray`_ of str, fiber type
              (e.g. ``'SCI'``, ``'SKY'``).

            All arrays have shape ``(nslits,)``.
        """
        return None

    def get_fiber_blocks(self, det):
        """
        Return the fiber block structure for a fiber-fed spectrograph.

        Spectrographs using the ``Fiber`` pypeline group their fibers into
        block-slits and must override this method.  See
        :meth:`pypeit.spectrographs.mmt_binospec.MMTBINOSPECSpectrograph.get_fiber_blocks`
        for the expected return structure.

        Parameters
        ----------
        det : :obj:`int`
            1-indexed detector number.

        Returns
        -------
        :obj:`list` of :obj:`dict`
            One dict per fiber block.

        Raises
        ------
        NotImplementedError
            Always, unless overridden by a ``Fiber``-pypeline spectrograph.
        """
        raise NotImplementedError(
            f"{self.__class__.__name__} uses pypeline='{self.pypeline}' but "
            "does not implement get_fiber_blocks(); it is required for the "
            "Fiber pypeline.")

    def identify_fibers_in_block(self, det, block_idx, detected_positions):
        """
        Map detected fiber positions within a block-slit to instrument fiber IDs.

        Spectrographs using the ``Fiber`` pypeline must override this method.
        See
        :meth:`pypeit.spectrographs.mmt_binospec.MMTBINOSPECSpectrograph.identify_fibers_in_block`
        for the expected return structure.

        Parameters
        ----------
        det : :obj:`int`
            1-indexed detector number.
        block_idx : :obj:`int`
            0-based block index.
        detected_positions : `numpy.ndarray`_
            Detected fiber peak pixel positions within the block-slit.

        Returns
        -------
        :obj:`dict`
            Keys ``'fiber_id'``, ``'fiber_name'``, ``'fiber_type'``, aligned
            with ``detected_positions``.

        Raises
        ------
        NotImplementedError
            Always, unless overridden by a ``Fiber``-pypeline spectrograph.
        """
        raise NotImplementedError(
            f"{self.__class__.__name__} uses pypeline='{self.pypeline}' but "
            "does not implement identify_fibers_in_block(); it is required for "
            "the Fiber pypeline.")

    def set_fiber_coordinates(self, sobjs, header):
        """
        Set the sky coordinates (``RA`` and ``DEC``) of extracted fiber
        spectra.

        The base-class method does nothing.  Fiber-fed spectrographs with a
        known mapping of fibers to the sky override it.

        Parameters
        ----------
        sobjs : :class:`~pypeit.specobjs.SpecObjs`
            Extracted spectra, modified in place.
        header : :class:`astropy.io.fits.Header`
            Primary header of the output spec1d file, with the pointing of the
            observation.
        """
        pass

    def get_ifu_datacube_meta(self, raw_hdr):
        """
        Return descriptive metadata for a fiber-IFU datacube.

        Used by :func:`pypeit.core.datacube.build_cube_common` to label the
        output WCS and FITS header.  Spectrographs that support more than one
        IFU mode use ``raw_hdr`` to distinguish them (e.g. by reading a mode
        or aperture keyword) and return the appropriate label.

        Parameters
        ----------
        raw_hdr : `astropy.io.fits.Header`_
            Primary header of the input file, so multi-mode instruments can
            select the active IFU mode.

        Returns
        -------
        :obj:`dict`
            Keys ``'name'`` (display/WCS name, e.g. ``'BINOSPEC IFU'``) and
            ``'mode'`` (short ``IFUMODE`` header label, e.g. ``'FIBER'``).

        Raises
        ------
        NotImplementedError
            Always, unless overridden by a fiber-IFU spectrograph.
        """
        raise NotImplementedError(
            f"{self.__class__.__name__} uses pypeline='{self.pypeline}' but "
            "does not implement get_ifu_datacube_meta(); it is required to "
            "build a fiber-IFU datacube.")

    def get_arc_extract_center(self, slitcen, slits, det):
        """
        Return adjusted slit centers for arc spectrum extraction.

        For most spectrographs, the arc is extracted at the geometric center
        of each slit.  Fiber-fed spectrographs may override this to place
        the extraction center on a fiber rather than in an inter-fiber gap.

        Parameters
        ----------
        slitcen : `numpy.ndarray`_
            Slit center traces, shape ``(nspec, nslits)``.
        slits : :class:`~pypeit.slittrace.SlitTraceSet`
            Slit traces.
        det : :obj:`int`
            1-indexed detector number.

        Returns
        -------
        `numpy.ndarray`_
            Adjusted slit center traces, same shape as ``slitcen``.
        """
        return slitcen

    @staticmethod
    def maskdef_spec_minmax(maskfile=None, maskdef_ids=None, nspec=None, shift=150):
        """
        Get the spectral min and max values of each slit from the mask definition file.

        This method is not defined for all spectrographs. This base-class
        method raises an exception.

        Args:
            maskfile (:obj:`str`, optional):
                The mask file to read the maskdef spec minmax from.
            maskdef_ids (:obj:`list`, optional):
                The list of maskdef IDs to match to the maskfile values.
            nspec (:obj:`int`, optional):
                The number of spectral pixels in the image.
            shift (:obj:`int`, optional):
                The shift to apply to the spec minmax. Default is 150.
                This is used to shift the spec minmax to account for the
                uncertainty in the maskdef spec minmax values.
        Returns:
            :obj:`tuple`: A tuple of two `numpy.ndarray`_ with the spec min and max values.
            If the maskfile, maskdef_ids, or nspec are not provided, None is returned for both min and max.
        """
        raise PypeItError(
            'This spectrograph does not support the use of mask design to get the maskdef spec '
            'minmax. Set `maskdef_spec_minmax=False`'
        )

    def configuration_keys(self):
        """
        Return the metadata keys that define a unique instrument
        configuration.

        This list is used by :class:`~pypeit.metadata.PypeItMetaData` to
        identify the unique configurations among the list of frames read
        for a given reduction.

        Returns:
            :obj:`list`: List of keywords of data pulled from file headers
            and used to construct the :class:`~pypeit.metadata.PypeItMetaData`
            object.
        """
        return ['dispname', 'dichroic', 'decker']

    def same_configuration(self, configs, check_keys=True):
        """
        Check if a set of instrument setup/configurations are all the same,
        within the tolerance set for this spectrograph for each configuration
        key.

        Args:
            configs (:obj:`dict`, array-like):
                A list or dictionary of configuration parameters.  Each list or
                dictionary element must be a dictionary with the values for the
                configuration-defining metadata parameters for this
                spectrograph.
            check_keys (:obj:`bool`, optional):
                Check that the keys in each configuration match the expected
                keys defined by :func:`configuration_keys`.  If False, the keys
                are set by the first configuration in ``configs``, *not* those
                returned by :func:`configuration_keys`.
        
        Returns:
            :obj:`bool`: Flag that all configurations in the list are the same.
        """
        cfg_id = list(configs.keys() if isinstance(configs, dict) else range(len(configs)))

        if check_keys:
            # The list of metadata keys used to define a unique configuration
            cfg_meta = self.configuration_keys()
            # Check that the relevant keys are in the first configuration
            for key in cfg_meta:
                if key not in configs[cfg_id[0]].keys():
                    raise PypeItError(f'Configuration {cfg_id[0]} missing required key, {key}.  Cannot '
                               'determine if configurations are the same!')
                if key not in self.meta.keys():
                    raise PypeItError(f'CODING ERROR: {key} is a configuration key but not defined in '
                               f'the metadata dictionary for {self.__class__.__name__}!')
        else:
            cfg_meta = configs[cfg_id[0]].keys()

        # Match against all of the other configurations
        for _cfg_id in cfg_id[1:]:
            matched = []
            for key in cfg_meta:
                if key not in configs[_cfg_id].keys():
                    raise PypeItError(f'Configuration {_cfg_id} missing required key, {key}.  Cannot '
                               'determine if configurations are the same!')
                # TODO: Instead check if 'rtol' exists and is not None?
                if isinstance(configs[cfg_id[0]][key], (float, np.floating)) \
                        and isinstance(configs[_cfg_id][key], (float, np.floating)):
                    
                    matched += [np.isclose(configs[_cfg_id][key], configs[cfg_id[0]][key], rtol=self.meta[key].get('rtol',0.0), atol=self.meta[key].get('atol',0.0), equal_nan=True)]
                else:
                    matched += [np.all(configs[cfg_id[0]][key] == configs[_cfg_id][key])]
            if not np.all(matched):
                # We found a difference so return
                return False
        # Went through all configurations and didn't find any differences
        return True

    def raw_header_cards(self):
        """
        Return additional raw header cards to be propagated in
        downstream output files for configuration identification.

        The list of raw data FITS keywords should be those used to populate
        the :meth:`~pypeit.spectrographs.spectrograph.Spectrograph.configuration_keys`
        or are used in :meth:`~pypeit.spectrographs.spectrograph.Spectrograph.config_specific_par`
        for a particular spectrograph, if different from the name of the
        PypeIt metadata keyword.

        This list is used by :meth:`~pypeit.spectrographs.spectrograph.Spectrograph.subheader_for_spec`
        to include additional FITS keywords in downstream output files.

        Returns:
            :obj:`list`: List of keywords from the raw data files that should
            be propagated in output files.
        """
        return []

    def modify_config(self, row, cfg):
        """
        Modify the configuration dictionary for a given frame. This method is
        used in :func:`~pypeit.metadata.PypeItMetaData.set_configurations` to
        modify in place the configuration requirement to assign a specific frame
        to the current setup.

        **This method is not defined for all spectrographs.**

        Args:
            row (`astropy.table.Row`_):
                The table row with the metadata for one frame.
            cfg (:obj:`dict`):
                Dictionary with metadata associated to a specific configuration.

        Returns:
            :obj:`dict`: modified dictionary with metadata associated to a
            specific configuration.
        """
        return cfg

    def valid_configuration_values(self):
        """
        Return a fixed set of valid values for any/all of the configuration
        keys.

        Method is undefined for the base class.

        Returns:
            :obj:`dict`: A dictionary with any/all of the configuration keys
            and their associated discrete set of valid values. If there are
            no restrictions on configuration values, None is returned.
        """
        pass


    def config_independent_frames(self):
        """
        Define frame types that are independent of the fully defined
        instrument configuration.

        This method returns a dictionary where the keys of the dictionary are
        the list of configuration-independent frame types. The value of each
        dictionary element can be set to one or more metadata keys that can
        be used to assign each frame type to a given configuration group. See
        :func:`~pypeit.metadata.PypeItMetaData.set_configurations` and how it
        interprets the dictionary values, which can be None.

        Returns:
            :obj:`dict`: Dictionary where the keys are the frame types that
            are configuration-independent and the values are the metadata
            keywords that can be used to assign the frames to a configuration
            group.
        """
        return {'bias': 'binning', 'dark': 'binning'}

    def final_config_frametypes(self, setup, table):
        """
        Correct the table frametype values for the given setup, if necessary.
        """

        pass

    def config_specific_setup_lines(self, subtbl, paths):
        """
        Return configuration lines to bake into a setup's PypeIt file.

        This hook is called once per setup when the setup's PypeIt file is
        generated -- by :func:`~pypeit.metadata.PypeItMetaData.write_pypeit`
        (the ``pypeit_setup`` command line) and by the setup GUI, both via
        :func:`merge_setup_cfg_lines` -- giving a
        spectrograph the chance to add configuration-specific parameters that
        depend on the raw data itself -- for example, the location of a
        mask-design file discovered next to the frames -- directly into the
        generated PypeIt file, instead of re-deriving them at run time.  The
        returned lines are merged into the setup's configuration block, so the
        user can see and edit them.

        Args:
            subtbl (`astropy.table.Table`_):
                The metadata rows belonging to this setup.
            paths (:obj:`list`):
                The unique raw-data directories for this setup.

        Returns:
            :obj:`list`: Configuration lines (formatted as they would appear in
            a PypeIt file) to merge into this setup's configuration.  The
            base-class implementation returns an empty list.
        """
        return []

    def merge_setup_cfg_lines(self, cfg_lines, subtbl, paths):
        """
        Merge :func:`config_specific_setup_lines` into a setup's config lines.

        This is the single place that folds the spectrograph's setup-time
        configuration additions (e.g. a discovered mask-design file) into the
        configuration block written to a PypeIt file, so every path that
        generates one -- ``pypeit_setup``
        (:func:`~pypeit.metadata.PypeItMetaData.write_pypeit`) and the setup
        GUI (:func:`~pypeit.gui.setup_gui.model.PypeItFileModel.save`) -- stays
        consistent.  The additions are merged into a fresh copy so nested
        sections combine cleanly and the shared, base ``cfg_lines`` are not
        mutated across setups.

        Args:
            cfg_lines (:obj:`list`):
                The base configuration lines for this setup.
            subtbl (`astropy.table.Table`_):
                The metadata rows belonging to this setup.
            paths (:obj:`list`):
                The unique raw-data directories for this setup.

        Returns:
            :obj:`list`: The merged configuration lines.  When
            :func:`config_specific_setup_lines` returns nothing, the input
            ``cfg_lines`` are returned unchanged (round-tripped through
            :class:`~configobj.ConfigObj`).
        """
        # Local import: configobj is only needed here, and importing it at
        # module scope would add it to a very widely imported module.
        import configobj
        setup_cfg = configobj.ConfigObj(cfg_lines)
        extra_lines = self.config_specific_setup_lines(subtbl, paths)
        if extra_lines:
            setup_cfg.merge(configobj.ConfigObj(extra_lines))
        return setup_cfg.write()

    def get_comb_group(self, fitstbl):
        """
        Automatically assign combination groups and background images by parsing
        known dither patterns.

        This method is used in
        :func:`~pypeit.metadata.PypeItMetaData.set_combination_groups`, and
        directly modifies the ``comb_id`` and ``bkg_id`` columns in the provided
        table.

        **This method is not defined for all spectrographs.**  This base-class
        implementation simply returns the input table.

        Args:
            fitstbl(`astropy.table.Table`_):
                The table with the metadata for all the frames.

        Returns:
            `astropy.table.Table`_: modified fitstbl.
        """
        return fitstbl

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        Returns:
            :obj:`list`: The list of keywords in the relevant
            :func:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        pypeit_keys = ['filename', 'frametype']
        # Core
        core_meta = meta.define_core_meta()
        pypeit_keys += list(core_meta.keys())  # Might wish to order these
        # Add in config_keys (if new)
        for key in self.configuration_keys():
            if key not in pypeit_keys:
                pypeit_keys.append(key)
        # Finish
        return pypeit_keys

    def compound_meta(self, headarr, meta_key):
        """
        Methods to generate metadata requiring interpretation of the header
        data, instead of simply reading the value of a header card.

        Method is undefined in this base class.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects.
            meta_key (:obj:`str`):
                Metadata keyword to construct.

        Returns:
            object: Metadata value read from the header(s).
        """
        pass

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        self.meta = {}

    def meta_key_map(self):
        """
        Print the mapping of the pypeit-specific metadata keywords to the
        header cards used for this spectrograph.

        .. note::
            Metadata keys with header cards that are None have no simple
            mapping between keyword and header card; their values are set by
            some combination of header keywords as defined by
            :func:`compound_meta` specific to each spectrograph.
        """
        meta_keys = list(self.meta.keys())
        meta_cards = [str(self.meta[key]['card']) for key in meta_keys]
        nk = max(12, max([len(key) for key in meta_keys]))
        nc = max(11, max([len(card) for card in meta_cards]))
        print('')
        print('{0}   {1}'.format('Metadata Key'.center(nk), 'Header Card'.center(nc)))
        print('-'*nk + '   ' + '-'*nc)
        for key, card in zip(meta_keys, meta_cards):
            print('{0}   {1}'.format(key.rjust(nk), card.rjust(nc)))
        print('')

    def get_detector_par(self, det, hdu=None):
        """
        Read/Set the detector metadata.

        This method is needed by some instruments that require the detector
        metadata to be interpreted from the output files. This method is
        undefined in the base class.
        """
        pass

    def get_mosaic_par(self):
        """
        Return the hard-coded parameters needed to construct detector mosaics.
        """
        pass

    @property
    def allowed_mosaics(self):
        """
        The list of allowed detector mosaics.

        For instruments with no allowed detector mosaics, this *must* be
        returned as an empty list.
        """
        return []

    def get_det_name(self, det):
        """
        Return a name for the detector or mosaic.

        This is a simple wrapper for
        :func:`pypeit.images.detector_container.DetectorContainer.get_name` or
        :func:`pypeit.images.mosaic.Mosaic.get_name`, depending on the type of
        ``det``.

        Args:
            det (:obj:`int`, :obj:`tuple`):
                The 1-indexed detector number(s).  If a tuple, it must include
                detectors designated as a viable mosaic for
                :attr:`spectrograph`; see
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.allowed_mosaics`.

        Returns:
            :obj:`str`: Name for the detector or mosaic.
        """
        if isinstance(det, tuple):
            # The "detector" is a mosaic.
            if det not in self.allowed_mosaics:
                raise PypeItError(f'{det} is not an allowed mosaic for {self.name}.')
            return Mosaic.get_name(self.allowed_mosaics.index(det)+1)

        # Single detector
        if det <= 0 or det > self.ndet:
            raise PypeItError(f'{det} is not a valid detector for {self.name}.')
        return DetectorContainer.get_name(det)

    def get_det_id(self, det):
        """
        Return an identifying index for the detector or mosaic.

        Args:
            det (:obj:`int`, :obj:`tuple`):
                The 1-indexed detector number(s).  If a tuple, it must include
                detectors designated as a viable mosaic for
                :attr:`spectrograph`; see
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.allowed_mosaics`.

        Returns:
            :obj:`int`: Unique index for the detector or mosaic.
        """
        if isinstance(det, tuple):
            # The "detector" is a mosaic.
            if det not in self.allowed_mosaics:
                raise PypeItError(f'{det} is not an allowed mosaic for {self.name}.')
            return self.allowed_mosaics.index(det)+1

        # Single detector
        if det <= 0 or det > self.ndet:
            raise PypeItError(f'{det} is not a valid detector for {self.name}.')
        return det

    def select_detectors(self, subset=None):
        """
        Vet and return a set of valid detectors or detector mosaics for this
        spectrograph.

        By default, the method returns a list selecting all the detectors
        individually.  A subset can be selected using one of the following
        methods:

            - If ``subset`` is a string, there are 2 options:

                - you're selecting a set of detector and spatial pixel
                  coordinate combinations needed to reduce a single slit; see
                  ``slitspatnum`` in the :ref:`pypeitpar`.  The string is parsed
                  into the list of relevant detectors.

                - you are inputing the detectors/mosaics in string format, e.g.
                  "3,(1,5)"

            - If ``subset`` is a list, integer, or tuple, it is parsed into a
              set of single detector or detector mosaics to reduce.

        Args:
            subset (:obj:`int`, :obj:`tuple`, :obj:`list`, :obj:`str`, optional):
                An object used select a subset of detectors to reduce.  See
                description above.  Note detectors are 1-indexed.

        Returns:
            :obj:`list`: List of unique detectors or detector mosaics to be
            reduced.

        Raises:
            PypeItError: Raised if any of the detectors or detector mosaics
            specified by ``subset`` are invalid.

        Examples:
            >>> from pypeit.spectrographs.keck_deimos import KeckDEIMOSSpectrograph
            >>> spectrograph = KeckDEIMOSSpectrograph()
            >>> spectrograph.select_detectors()
            [1, 2, 3, 4, 5, 6, 7, 8]
            >>> spectrograph.select_detectors(subset=3)
            [3]
            >>> spectrograph.select_detectors(subset=(3,4))
            PypeItError: The allowed values are det=[1, 2, 3, 4, 5, 6, 7, 8, (1, 5), (2, 6), (3, 7), (4, 8)]
            >>> spectrograph.select_detectors(subset=(3,7))
            [(3, 7)]
            >>> spectrograph.select_detectors(subset=[(1,5),(2,6)])
            [(1,5), (2, 6)]
            >>> spectrograph.select_detectors(subset='DET01:10')
            [1]
            >>> spectrograph.select_detectors(subset=['DET01:10','DET05:10'])
            [1, 5]
            >>> spectrograph.select_detectors(subset="3,(1,5)")
            [3, (1, 5)]
            >>> spectrograph.select_detectors(subset="[3,(1,5)]")
            [3, (1, 5)]
        """
        if subset is None:
            return np.arange(1, self.ndet+1).tolist()

        # Parse subset if it's a string (single slitspatnum) or a list of slitspatnums
        if (isinstance(subset, str) and ':' in subset) or \
                (isinstance(subset, list) and np.all([isinstance(ss, str) for ss in subset])
                 and np.all([':' in ss for ss in subset])):
            subset_list = [subset] if isinstance(subset, str) else subset
            # Convert detector to int/tuple
            new_dets = []
            for ss in subset_list:
                parsed_det = parse.parse_slitspatnum(ss)[0][0]
                if 'DET' in parsed_det:
                    idx = np.where(self.list_detectors().flatten() == parsed_det)[0][0]
                    new_dets.append(idx+1)
                elif 'MSC' in parsed_det:
                    idx = np.where(self.list_detectors(mosaic=True) == parsed_det)[0][0]
                    new_dets.append(self.allowed_mosaics[idx])
            _subset = new_dets
        elif isinstance(subset, str):
            # Is it in square brackets (i.e. a list)`?  If not, do so
            if subset[0] != '[':
                subset = '[' + subset + ']'
            # Convert to a list of int and tuple
            _subset = ast.literal_eval(subset)  
        elif isinstance(subset, (int, tuple)):
            _subset = [subset]
        else:
            _subset = subset

        allowed = np.arange(1, self.ndet+1).tolist() + self.allowed_mosaics
        if any([s not in allowed for s in _subset]):
            raise PypeItError(
                'Selected detectors or detector mosaics contain invalid values.  The allowed '
                f'values are det={allowed}'
            )

        # Require the list contains unique items
        # DP: I had to modify this, because list(set(_subset)) was changing the order of the detectors
        unique_subset = []
        for item in _subset:
            if item not in unique_subset:
                unique_subset.append(item)

        return unique_subset

    @property
    def default_mosaic(self):
        """
        Return the default detector mosaic.

        For instruments with no allowed detector mosaics, this *must* be
        returned as None.
        """
        return None

    def validate_det(self, det):
        """
        Validate the detector(s) provided.

        Args:
            det (:obj:`int`, :obj:`tuple`):
                Selection of 1-indexed detector(s).  An image mosaic is selected
                using a :obj:`tuple` with the detectors in the mosaic, which
                must be one of the allowed mosaics returned by
                :func:`allowed_mosaics`.

        Returns:
            :obj:`tuple`: Returns the number of detectors and a tuple with the
            validated detectors.  If ``det`` is provided as a single integer,
            the latter is just a one-element tuple.  Otherwise, it is identical
            to the input ``det`` tuple, assuming the validation was successful.
        """
        if isinstance(det, tuple):
            if det not in self.allowed_mosaics:
                raise PypeItError(f'Selected detectors {det} are not an allowed mosaic for {self.name}.')
            return len(det), det
        if not isinstance(det, (int, np.integer)):
            raise PypeItError(f'Provided det must have type tuple or integer, not {type(det)}.')
        return 1, (det,)

    @staticmethod
    def fits_to_pypeit_section(section):
        """
        Flip a FITS image-section string into the PypeIt (numpy) order.

        Many instruments provide image sections (e.g., ``TRIMSEC``,
        ``BIASSEC``) in the FITS convention, ``[x1:x2, y1:y2]``, where x
        is the NAXIS1 axis and y is the NAXIS2 axis.  PypeIt parses
        these strings in numpy (row, column) order (see
        :func:`~pypeit.core.parse.sec2slice`), so the two axes must be
        swapped.

        Parameters
        ----------
        section : :obj:`str`
            Image section in the FITS convention, e.g.
            ``'[1:366,1:4099]'``.

        Returns
        -------
        :obj:`str`
            Image section with the axes swapped, e.g.
            ``'[1:4099,1:366]'``.
        """
        xsec, ysec = section.strip().strip('[]').split(',')
        return f'[{ysec.strip()},{xsec.strip()}]'

    def get_rawimage(self, raw_file, det, sec_includes_binning=False):
        """
        Read raw spectrograph image files and return data and relevant metadata
        needed for image processing.

        .. warning::

            - When reading multiple detectors for a mosaic, this function
              expects all detector arrays to have exactly the same shape.

        Parameters
        ----------
        raw_file : :obj:`str`, `Path`_
            File to read
        det : :obj:`int`, :obj:`tuple`
            1-indexed detector(s) to read.  An image mosaic is selected using a
            :obj:`tuple` with the detectors in the mosaic, which must be one of
            the allowed mosaics returned by :func:`allowed_mosaics`.
        sec_includes_binning : :obj:`bool`, optional
            Some instruments use hard-coded image-section strings to define the
            data and overscan regions, which are then automatically adjusted by
            the on-chip binning read from the header.  Others read the data and
            overscan sections directly from the header.  If these sections
            *include* the on-chip binning automatically when the image is
            written, this flag should be set to true so that this reader returns
            the correct image sections.

        Returns
        -------
        detector_par : :class:`~pypeit.images.detector_container.DetectorContainer`, :class:`~pypeit.images.mosaic.Mosaic`
            Detector metadata parameters for one or more detectors.
        raw_img : `numpy.ndarray`_
            Raw image for this detector.  Shape is 2D if a single detector image
            is read and 3D if multiple detectors are read.  E.g., the image from
            the first detector in the tuple is accessed using ``raw_img[0]``.
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file
        exptime : :obj:`float`
            Exposure time *in seconds*.
        rawdatasec_img : `numpy.ndarray`_
            Data (Science) section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.  Shape
            is identical to ``raw_img``.
        oscansec_img : `numpy.ndarray`_
            Overscan section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.  Shape
            is identical to ``raw_img``.
        """
        # Check extension and then open
        self._check_extensions(raw_file)
        hdu = io.fits_open(raw_file, ignore_missing_end=True, output_verify='ignore',
                           ignore_blank=True)

        # Validate the entered (list of) detector(s)
        nimg, _det = self.validate_det(det)

        # Grab the detector or mosaic parameters
        mosaic = None if nimg == 1 else self.get_mosaic_par(det, hdu=hdu)
        detectors = [self.get_detector_par(det, hdu=hdu)] if nimg == 1 else mosaic.detectors

        # Grab metadata from the header
        # NOTE: These metadata must be *identical* for all images when reading a
        # mosaic
        headarr = self.get_headarr(hdu)

        # Exposure time (used by RawImage)
        # NOTE: This *must* be (converted to) seconds.
        exptime = self.get_meta_value(headarr, 'exptime')

        # Binning
        if sec_includes_binning:
            # The section in the header includes the binning, so set it to None
            # here.
            binning_raw = None
        else:
            binning = self.get_meta_value(headarr, 'binning')
            # NOTE: This means that `specaxis` must be the same for all detectors in
            # a mosaic
            if detectors[0]['specaxis'] == 1:
                binning_raw = (',').join(binning.split(',')[::-1])
            else:
                binning_raw = binning

        # Always assume normal FITS header formatting
        one_indexed = True
        include_last = True
        require_dim = 2

        # Read the image(s)
        raw_img = [None]*nimg
        rawdatasec_img = [None]*nimg
        oscansec_img = [None]*nimg
        for i in range(nimg):

            # Raw image
            raw_img[i] = hdu[detectors[i]['dataext']].data.astype(float)
            # Raw data from some spectrograph (i.e. FLAMINGOS2) have an addition
            # extention, so I add the following two lines. It's easier to change
            # here than writing another get_rawimage function in the
            # spectrograph file.
            # TODO: This feels dangerous, but not sure what to do about it...
            if raw_img[i].ndim != 2:
                raw_img[i] = np.squeeze(raw_img[i])
            if raw_img[i].ndim != 2:
                raise PypeItError(f"Raw images must be 2D; check extension {detectors[i]['dataext']} "
                           f"of {raw_file}.")

            for section in ['datasec', 'oscansec']:

                # Get the data sections from the detector object (see get_detector_par above)
                # TODO: Add ability to incude user windowing (e.g., Kast Red)
                image_sections = detectors[i][section]

                # Initialize the image (0 means no amplifier)
                pix_img = np.zeros(raw_img[i].shape, dtype=int)
                for j in range(detectors[i]['numamplifiers']):

                    if image_sections is not None:  # and image_sections[i] is not None:
                        # Convert the (FITS) data section from a string to a slice
                        datasec = parse.sec2slice(image_sections[j], one_indexed=one_indexed,
                                                  include_end=include_last, require_dim=require_dim,
                                                  binning=binning_raw)
                        # Assign the amplifier
                        pix_img[datasec] = j+1

                # Finish
                if section == 'datasec':
                    rawdatasec_img[i] = pix_img.copy()
                else:
                    oscansec_img[i] = pix_img.copy()

        if nimg == 1:
            # Return single image
            return detectors[0], raw_img[0], hdu, exptime, rawdatasec_img[0], oscansec_img[0]

        if any([img.shape != raw_img[0].shape for img in raw_img[1:]]):
            raise PypeItError('All raw images in a mosaic must have the same shape.')
        # Return all images for mosaic
        return mosaic, np.array(raw_img), hdu, exptime, np.array(rawdatasec_img), \
                np.array(oscansec_img)

    def get_lamps_status(self, headarr):
        """
        Return a string containing the information on the lamp status.

        Args:
            headarr (:obj:`list`):
                A list of 1 or more `astropy.io.fits.Header`_ objects.

        Returns:
            :obj:`str`: A string that uniquely represents the lamp status.
        """
        # Loop through all lamps and collect their status
        kk = 1
        lampstat = []
        while True:
            lampkey = 'lampstat{:02d}'.format(kk)
            if lampkey not in self.meta.keys():
                break
            # Pull value from header
            lampstat += self.get_meta_value(headarr, lampkey)
            kk += 1
        return "_".join(lampstat)

    def get_meta_value(self, inp, meta_key, required=False,
                       ignore_bad_header=False,
                       usr_row=None, no_fussing=False):
        """
        Return meta data from a given file (or its array of headers).

        Args:
            inp (:obj:`str`, :obj:`list`, `Path`_, `astropy.io.fits.Header`_, `astropy.table.Table`_):
                Input filename, an `astropy.io.fits.Header`_ object, or a list
                of `astropy.io.fits.Header`_ objects.  Or a row from the
                metadata table. If None, function simply returns None without
                issuing any warnings/errors, unless ``required`` is True.
            meta_key (:obj:`str`, :obj:`list`):
                A (list of) string(s) with the keywords to read from the file
                header(s).
            required (:obj:`bool`, optional):
                The metadata are required and must be available. If it is not,
                the method will raise an exception.  Metadata requirements can
                be globally defined and/or frame-type specific for each
                spectrograph, which will override any value given here.  See the
                ``required`` and ``required_ftype`` keyword in
                ``self.meta[meta_key]``.
            ignore_bad_header (:obj:`bool`, optional):
                PypeIt expects certain metadata values to have specific
                datatypes. If the keyword finds the appropriate data but it
                cannot be cast to the correct datatype, this parameter
                determines whether or not the method raises an exception. If
                True, the incorrect type is ignored. It is recommended that this
                be False unless you know for sure that PypeIt can proceed
                appropriately.  This flag takes precedence over ``required``;
                i.e., if ``ignore_bad_header`` is True, ``required`` is ignored.
            usr_row (`astropy.table.Table`_, optional):
                A single row table with the user-supplied frametype. This is
                used to determine if the metadata value is required for each
                frametype. Must contain a columns called `frametype`;
                everything else is ignored.
            no_fussing (:obj:`bool`, optional):
                No type checking or anything. Just pass back the first value
                retrieved. This is mainly for bound pairs of meta, e.g.
                ra/dec.

        Returns:
            Value recovered for (each) keyword.  Can be None.
        """
        headarr = None

        # If the input is a metadata table, return the desired value
        if isinstance(inp, Table):
            try:
                return inp[meta_key][0]
            except KeyError:
                # If the key is not present (e.g., this is an older PypeIt file
                #   and we are striving for backwards-compatability), get the
                #   filename from the table row and proceed as below.
                headarr = self.get_headarr(inp['filename'][0])

        # Otherwise, this set of statements pulls the Header array for the file in question
        elif isinstance(inp, (str, Path, fits.HDUList)):
            headarr = self.get_headarr(inp)
        elif inp is None or isinstance(inp, list):
            headarr = inp
        elif isinstance(inp, fits.Header):
            headarr = [inp]
        else:
            raise PypeItError(f'Unrecognized type for input: {type(inp)}')

        if headarr is None:
            if required:
                raise PypeItError(f'Unable to access required metadata value for {meta_key}.  Input is '
                           f'either a bad file or an invalid argument to get_meta_value: {inp}.')
            return None

        # Loop?
        if isinstance(meta_key, list):
            return [self.get_meta_value(headarr, key, required=required) for key in meta_key]

        # Are we prepared to provide this meta data?
        if meta_key not in self.meta.keys():
            if required:
                raise PypeItError("Need to allow for meta_key={} in your meta data".format(meta_key))
            else:
                log.warning("Requested meta data for meta_key={} does not exist...".format(meta_key))
                return None

        # If we are pulling metadata from a PypeIt-produced file (e.g., spec2d_*.fits),
        #   then we KNOW that the desired metadata key exists as a FITS keyword already.
        #   Return it now and skip all the gynmastics
        if headarr[0].get('PIPELINE','').strip() == 'PYPEIT':
            return headarr[0][meta_key.upper()]

        # Is this meta required for this frame type (Spectrograph specific)
        if 'required_ftypes' in self.meta[meta_key] and usr_row is not None:
            required = False
            for ftype in self.meta[meta_key]['required_ftypes']:
                if ftype in usr_row['frametype']:
                    required = True

        # Check if this meta key is required
        if 'required' in self.meta[meta_key].keys():
            required = self.meta[meta_key]['required']

        # Is this not derivable?  If so, use the default
        #   or search for it as a compound method
        value = None
        try:
            # TODO: Change so that 'card' isn't a required keyword?  ala:
            # if 'card' not in self.meta[meta_key].keys() or self.meta[meta_key]['card'] is None:
            if self.meta[meta_key]['card'] is None:
                if 'default' in self.meta[meta_key].keys():
                    value = self.meta[meta_key]['default']
                elif 'compound' in self.meta[meta_key].keys():
                    value = self.compound_meta(headarr, meta_key)
                else:
                    raise PypeItError(f"Failed to load spectrograph value for meta: {meta_key}")
            else:
                # Grab from the header, if we can
                value = headarr[self.meta[meta_key]['ext']][self.meta[meta_key]['card']]
        except (KeyError, TypeError) as e:
            if ignore_bad_header or not required:
                log.warning(f"Bad Header key ({meta_key}), but we'll try to continue on..")
            else:
                raise e

        # Return now?
        if no_fussing:
            return value

        # Deal with 'special' cases
        if meta_key in ['ra', 'dec'] and value is not None:
            # TODO: Can we get rid of the try/except here and instead get to the heart of the issue?
            try:
                ra, dec = meta.convert_radec(self.get_meta_value(headarr, 'ra', no_fussing=True),
                                    self.get_meta_value(headarr, 'dec', no_fussing=True))
            except:
                log.warning('Encounter invalid value of your coordinates. Give zeros for both RA and DEC')
                ra, dec = 0.0, 0.0
            value = ra if meta_key == 'ra' else dec

        # JFH Added this bit of code to deal with situations where the
        # header card is there but the wrong type, e.g. MJD-OBS =
        # 'null'
        try:
            if self.meta_data_model[meta_key]['dtype'] == str:
                retvalue = str(value).strip()
            elif self.meta_data_model[meta_key]['dtype'] == int:
                retvalue = int(value)
            elif self.meta_data_model[meta_key]['dtype'] == float:
                retvalue = float(value)
            elif self.meta_data_model[meta_key]['dtype'] == tuple:
                if not isinstance(value, tuple):
                    raise PypeItError('dtype for {0} is tuple, but value '.format(meta_key)
                               + 'provided is {0}.  Casting is not possible.'.format(type(value)))
                retvalue = value
            castable = True
        except:
            retvalue = None
            castable = False

        # JFH Added the typing to prevent a crash below when the header
        # value exists, but is the wrong type. This causes a crash
        # below when the value is cast.
        if value is None or not castable:
            # Was this required?
            if required:
                kerror = True
                if not ignore_bad_header:
                    # Is this meta required for this frame type (Spectrograph specific)
                    if ('required_ftypes' in self.meta[meta_key]) and (usr_row is not None):
                        kerror = False
                        # Is it required?
                        # TODO: Use numpy.isin ?
                        for ftype in usr_row['frametype'].split(','):
                            if ftype in self.meta[meta_key]['required_ftypes']:
                                kerror = True
                    # Bomb out?
                    if kerror:
                        raise PypeItError('Required meta "{0}" did not load!'.format(meta_key)
                                   + 'You may have a corrupt header.')
                else:
                    log.warning('Required card {0} missing '.format(self.meta[meta_key]['card'])
                              + 'from your header.  Proceeding with risk...')
            return None

        # Return
        return retvalue

    def compute_parangle(self, headarr, obstime=None):
        """
        Compute the parallactic angle at the midpoint of an exposure.

        This is intended for spectrographs whose raw headers do not record
        the parallactic angle; e.g., it can be called by the
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compound_meta`
        method of any derived class to construct the ``parangle`` metadata.
        The pointing (``ra``, ``dec``), exposure start (``mjd``), and exposure
        time (``exptime``) are read from the headers using
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.get_meta_value`,
        and the observatory location is taken from ``telescope``.  See
        :func:`~pypeit.core.meta.parallactic_angle` for the definition of the
        angle.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects for the raw frame.
            obstime (:obj:`float`, :obj:`str`, or `astropy.time.Time`_, optional):
                UT of the *start* of the exposure, used instead of the
                ``mjd`` metadata; e.g., when another header card gives a more
                accurate start time.  A :obj:`float` is interpreted as an MJD,
                a :obj:`str` is parsed by `astropy.time.Time`_ (e.g. an ISOT
                string), and an `astropy.time.Time`_ is used directly.  If
                None, the ``mjd`` metadata is used.

        Returns:
            :obj:`float`: The parallactic angle (North through East) at the
            midpoint of the exposure in radians, in the range
            :math:`[-\\pi, \\pi)`.
        """
        ra, dec, obstime, exptime = self._exposure_pointing(headarr, obstime=obstime)
        return meta.parallactic_angle(ra, dec, obstime, self.telescope['longitude'],
                                      self.telescope['latitude'],
                                      self.telescope['elevation'], exptime=exptime)

    def compute_airmass(self, headarr, obstime=None):
        """
        Compute the airmass at the midpoint of an exposure.

        This is intended for spectrographs whose raw headers do not record
        the airmass, or record it only at the start of the exposure; e.g., it
        can be called by the
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compound_meta`
        method of any derived class to construct the ``airmass`` metadata.
        The headers are read and the observatory location is set as for
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compute_parangle`.
        See :func:`~pypeit.core.meta.airmass`.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects for the raw frame.
            obstime (:obj:`float`, :obj:`str`, or `astropy.time.Time`_, optional):
                UT of the *start* of the exposure, used instead of the
                ``mjd`` metadata; see
                :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compute_parangle`.

        Returns:
            :obj:`float`: The airmass at the midpoint of the exposure, or
            `numpy.nan` if the pointing is below the horizon.
        """
        ra, dec, obstime, exptime = self._exposure_pointing(headarr, obstime=obstime)
        return meta.airmass(ra, dec, obstime, self.telescope['longitude'],
                            self.telescope['latitude'], self.telescope['elevation'],
                            exptime=exptime)

    def _exposure_pointing(self, headarr, obstime=None):
        """
        Read the pointing, start time, and exposure time of a raw frame.

        Used by
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compute_parangle`
        and
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.compute_airmass`.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects for the raw frame.
            obstime (:obj:`float`, :obj:`str`, or `astropy.time.Time`_, optional):
                UT of the start of the exposure.  If None, the ``mjd``
                metadata is used.

        Returns:
            :obj:`tuple`: The RA and Dec (decimal degrees), the start of the
            exposure, and the exposure time (s).
        """
        self._check_telescope()
        ra = self.get_meta_value(headarr, 'ra', required=True)
        dec = self.get_meta_value(headarr, 'dec', required=True)
        exptime = self.get_meta_value(headarr, 'exptime', required=True)
        if obstime is None:
            obstime = self.get_meta_value(headarr, 'mjd', required=True)
        return ra, dec, obstime, exptime

    def get_wcs(self, hdr, slits, platescale, wave0, dwv, spatial_scale=None):
        """
        Construct/Read a World-Coordinate System for a frame.

        This is undefined in the base class.

        Args:
            hdr (`astropy.io.fits.Header`_):
                The header of the raw frame. The information in this
                header will be extracted and returned as a WCS.
            slits (:class:`~pypeit.slittrace.SlitTraceSet`):
                Slit traces.
            platescale (:obj:`float`):
                The platescale of an unbinned pixel in arcsec/pixel (e.g.
                detector.platescale).
            wave0 (:obj:`float`):
                The wavelength zeropoint.
            dwv (:obj:`float`):
                Change in wavelength per spectral pixel.
            spatial_scale (:obj:`float`, None, optional):
                The spatial scale (units=arcsec/pixel) of the WCS to be used.
                This variable is fixed, and is independent of the binning.
                If spatial_scale is set, it will be used for the spatial size
                of the WCS and the platescale will be ignored. If None, then
                the platescale will be used.

        Returns:
            `astropy.wcs.WCS`_: The world-coordinate system.
        """
        log.warning("No WCS setup for spectrograph: {0:s}".format(self.name))
        return None

    @staticmethod
    def slice_pixel_bins(minmax):
        """
        Calculate the edges of the bins along the slices of a datacube at the
        native sampling of the spectrograph.

        Every bin is one pixel wide, and it is centered on an integer pixel
        coordinate, so that the bins match the pixels of the WCS of the frame.

        Parameters
        ----------
        minmax : :class:`numpy.ndarray`
            The minimum and maximum pixel coordinate along each slice; see
            :func:`get_datacube_bins`.  The shape is (nslits, 2).

        Returns
        -------
        bins : :class:`numpy.ndarray`
            The bin edges.  They cover the full extent of all pixels.
        """
        first, last = np.floor(np.min(minmax[:,0])), np.ceil(np.max(minmax[:,1]))
        return np.arange(first, last + 2) - 0.5

    def get_datacube_bins(self, slitlength, minmax, num_wave):
        r"""
        Calculate the bin edges to be used when making a datacube.

        Args:
            slitlength (:obj:`int`):
                Length of the slit in pixels.  Not used: the number of bins
                along the slices is set by ``minmax``.
            minmax (`numpy.ndarray`_):
                An array with the minimum and maximum pixel locations on each
                slit, in the spatial pixel coordinates of the WCS of the
                frame. Shape must be :math:`(N_{\rm slits},2)`, and is
                typically the array returned by
                :func:`~pypeit.slittrace.SlitTraceSet.get_radec_image`.
            num_wave (:obj:`int`):
                Number of wavelength steps.  Given by::
                    int(round((wavemax-wavemin)/delta_wave))

        Returns:
            :obj:`tuple`: Three 1D `numpy.ndarray`_ providing the bins to use
            when constructing a histogram of the spec2d files. The elements
            are :math:`(\lambda,y,x)`, matching the wavelength-first axis
            order used throughout :mod:`~pypeit.core.datacube`.
        """
        log.warning("No datacube setup for spectrograph: {0:s}".format(self.name))
        return None

    def fit_2d_det_response(self, det_resp, gpmask):
        r"""
        Perform a 2D model fit to the instrument-specific detector response.

        Args:
            det_resp(`numpy.ndarray`_):
                An image of the detector response.
            gpmask (`numpy.ndarray`_):
                Good pixel mask (True=good), the same shape as ff_struct.

        Returns:
            `numpy.ndarray`_: A model fit to the detector response.
        """
        log.warning("2D detector response is not implemented for spectrograph: {0:s}".format(self.name))
        return np.ones_like(det_resp)

    def fit_spat_flexure(self, spat_flexure, polyord=0, slit_cen=None, gpm=None):
        """
        Post-process the measured spatial flexure of the slit edges.

        By default, the spatial flexure of the left and right edges is fit
        separately with a polynomial, as a function of the spatial position of
        the slits, with iterative rejection of outliers; see
        :func:`~pypeit.core.flexure.fit_spat_flexure`.  Spectrographs can
        override this method to post-process the spatial flexure in their own
        way.

        Parameters
        ----------
        spat_flexure : `numpy.ndarray`_
            The spatial flexure in pixels.  This is a 2D array with the
            shape (number of slits, 2). spat_flexure[:,0] have the raw
            spatial flexure values of the left edges, and spat_flexure[:,1]
            have the raw spatial flexure values of the right edges.
        polyord : :obj:`int`, optional
            The order of the polynomial to fit to the spatial flexure.
            Must be >= 0.
        slit_cen : `numpy.ndarray`_, optional
            The spatial position of each slit, with shape (number of
            slits,).  If None, the slit index is used.
        gpm : `numpy.ndarray`_, optional
            Boolean array with the same shape as ``spat_flexure``, which is
            True for the slit edges with a measured spatial flexure.  Only
            these edges are used in the fit.  If None, all edges are used.

        Returns
        -------
        `numpy.ndarray`_
            The spatial flexure in pixels.  This is a 2D array with the shape
            (number of slits, 2). spat_flexure[:,0] have the spatial flexure
            values of the left edges, and spat_flexure[:,1] have the spatial
            flexure values of the right edges.
        """
        # NOTE: Imported here to avoid circular imports
        from pypeit.core import flexure
        _slit_cen = np.arange(spat_flexure.shape[0], dtype=float) if slit_cen is None else slit_cen
        return flexure.fit_spat_flexure(spat_flexure, _slit_cen, polyord, gpm=gpm)

    def validate_metadata(self):
        """
        Validates the definitions of the Spectrograph metadata by making a
        series of comparisons to the metadata model defined by
        :func:`pypeit.core.meta.define_core_meta` and :attr:`meta`.
        """
        # Load up
        # TODO: Can we indicate if the metadata element is core instead
        # of having to call both of these?
        core_meta = meta.define_core_meta()
        # KBW: These should have already been defined to self
        #meta_data_model = meta.get_meta_data_model()

        # Check core
        core_keys = np.array(list(core_meta.keys()))
        indx = np.logical_not(np.isin(core_keys, list(self.meta.keys())))
        if np.any(indx):
            raise PypeItError('Required keys {0} not defined by spectrograph!'.format(core_keys[indx]))

        # Check for rtol for config keys that are type float
        config_keys = np.array(self.configuration_keys())
        indx = ['rtol' not in self.meta[key].keys() if self.meta_data_model[key]['dtype'] == float
                    else False for key in config_keys]
        if np.any(indx):
            raise PypeItError('rtol not set for {0} keys in spectrograph meta!'.format(config_keys[indx]))

        # Now confirm all meta are in the data model
        meta_keys = np.array(list(self.meta.keys()))
        indx = np.logical_not(np.isin(meta_keys, list(self.meta_data_model.keys())))
        if np.any(indx):
            raise PypeItError('Meta data keys {0} not in metadata model'.format(meta_keys[indx]))

    def get_headarr(self, inp, strict=True):
        """
        Read the header data from all the extensions in the file.

        Args:
            inp (:obj:`str`, `Path`_, `astropy.io.fits.HDUList`_):
                Name of the file to read or the previously opened HDU list.  If
                None, the function will simply return None.
            strict (:obj:`bool`, optional):
                Function will fault if :func:`fits.getheader` fails to read
                any of the headers. Set to False to report a warning and
                continue.

        Returns:
            :obj:`list`: A list of `astropy.io.fits.Header`_ objects with the
            extension headers.  If ``strict`` is False and ``inp`` is a file
            name to be opened, the function will return None if
            :func:`~pypeit.io.fits_open` faults for any reason.
        """
        if inp is None:
            return None

        # Faster to open the whole file and then assign the headers,
        # particularly for gzipped files (e.g., DEIMOS)
        if isinstance(inp, (str, Path)):
            self._check_extensions(inp)
            try:
                hdul = io.fits_open(inp)
            except:
                if strict:
                    raise PypeItError(f'Cannot open {inp}.')
                else:
                    log.warning(f'Cannot open {inp}.  Proceeding, but consider removing this file!')
                    return None
        elif isinstance(inp, (list, fits.HDUList)):
            # TODO: If a list, check that the list elements are HDUs?
            hdul = inp
        else:
            raise PypeItError(f'Input to get_headarr has incorrect type: {type(inp)}.')
        return [hdu.header for hdu in hdul]

    def check_frame_type(self, ftype, fitstbl, exprng=None):
        """
        Check for frames of the provided type.

        Args:
            ftype (:obj:`str`):
                Type of frame to check. Must be a valid frame type; see
                frame-type :ref:`frame_type_defs`.
            fitstbl (`astropy.table.Table`_):
                The table with the metadata for one or more frames to check.
            exprng (:obj:`list`, optional):
                Range in the allowed exposure time for a frame of type
                ``ftype``. See
                :func:`pypeit.core.framematch.check_frame_exptime`.

        Returns:
            `numpy.ndarray`_: Boolean array with the flags selecting the
            exposures in ``fitstbl`` that are ``ftype`` type frames.

        Raises:
            NotImplementedError:
                Raised by the base class to denote that any derived class has
                not been properly defined.
        """
        raise NotImplementedError('Frame typing not defined for {0}.'.format(self.name))

    def vet_assigned_ftypes(self, type_bits, fitstbl):
        """
        NOTE: this function should only be called when running pypeit_setup,
        in order to not overwrite any user-provided frame types.

        This method checks the assigned frame types for consistency.
        For frames that are assigned both the science and standard types,
        this method chooses the one that is most likely, by checking if the
        frames are within 10 arcmin of a listed standard star.

        In addition, this method can perform other checks on the assigned frame types
        that are spectrograph-specific.

        Args:
            type_bits (`numpy.ndarray`_):
                Array with the frame types assigned to each frame.
            fitstbl (:class:`~pypeit.metadata.PypeItMetaData`):
                The class holding the metadata for all the frames.

        Returns:
            `numpy.ndarray`_: The updated frame types.

        """
        # For frames that are assigned both science and standard types, choose the one that is most likely
        # find frames that are assigned both science and standard star types
        indx = fitstbl.type_bitmask.flagged(type_bits, flag='standard') & \
               fitstbl.type_bitmask.flagged(type_bits, flag='science')
        if np.any(indx):
            log.warning('Some frames are assigned both science and standard types. Choosing the most likely type.')
            if 'ra' not in fitstbl.keys() or 'dec' not in fitstbl.keys():
                log.warning('Sky coordinates are not available. Standard stars cannot be identified.')
                # turn off the standard flag for all frames
                type_bits[indx] = fitstbl.type_bitmask.turn_off(type_bits[indx], flag='standard')
                return type_bits
            # check if any coordinates are None
            none_coords = indx & ((fitstbl['ra'] == 'None') | (fitstbl['dec'] == 'None') |
                                  np.isnan(fitstbl['ra']) | np.isnan(fitstbl['dec']))
            if np.any(none_coords):
                log.warning('The following frames have None coordinates. '
                          'They could be a twilight flat frame that was missed by the automatic identification')
                [log.warning(f'        {f}') for f in fitstbl['filename'][none_coords]]
                # turn off the standard star flag for these frames
                type_bits[none_coords] = fitstbl.type_bitmask.turn_off(type_bits[none_coords], flag='standard')

            # If the frame is within 10 arcmin of a listed standard star, then it is probably a standard star
            # Find the nearest standard star to each frame that is assigned both science and standard types
            # deal with possible None coordinates
            is_std = np.array([], dtype=bool)
            for ra, dec in zip(fitstbl['ra'], fitstbl['dec']):
                if ra == 'None' or dec == 'None' or np.isnan(ra) or np.isnan(dec):
                    is_std = np.append(is_std, False)
                else:
                    is_std = np.append(is_std, 
                        standard.get_archive_standard(ra, dec, tol=10., check=True)
                    )

            # Of the frames assigned both types, turn off the science flag for those that are
            # found to be standard stars, and the standard flag for the others.  Frames assigned
            # only one of the two types are left unchanged.
            foundstd = indx & is_std
            notstd = indx & np.logical_not(is_std)
            type_bits[foundstd] = fitstbl.type_bitmask.turn_off(type_bits[foundstd], flag='science')
            type_bits[notstd] = fitstbl.type_bitmask.turn_off(type_bits[notstd], flag='standard')

        return type_bits

    def cache_metadata(self, fitstbl):
        """
        Cache information from the full metadata table for later use when
        reading or processing raw images.

        This method is called every time a
        :class:`~pypeit.metadata.PypeItMetaData` object is instantiated,
        including during setup when the metadata may be incomplete (e.g.,
        frame types may not have been assigned yet).  Implementations must
        therefore be cheap and idempotent: record what is needed and defer
        any expensive processing.  The base class does nothing; spectrographs
        read out up-the-ramp record the reduction directory and dark frames
        via :class:`~pypeit.spectrographs.ramp_spectrograph.RampSpectrograph`.

        Args:
            fitstbl (:class:`~pypeit.metadata.PypeItMetaData`):
                The class holding the metadata for all the frames.
        """
        pass

    def preprocess_ramp_file(self, raw_file, redux_path, rampfit_dir='RampFit',
                             force=False):
        """
        Fit one raw up-the-ramp cube and cache its 2D count-rate image.

        Only spectrographs read out up-the-ramp support this; they mix in
        :class:`~pypeit.spectrographs.ramp_spectrograph.RampSpectrograph`,
        which supplies the implementation (see
        :func:`~pypeit.spectrographs.ramp_spectrograph.RampSpectrograph.preprocess_ramp_file`),
        and report :attr:`is_up_the_ramp` True.  The base class does not
        support ramp fitting.

        Args:
            raw_file (:obj:`str`, `Path`_):
                Path to the raw up-the-ramp cube to fit.
            redux_path (:obj:`str`, `Path`_):
                The reduction directory holding the ramp-fit subdirectory.
            rampfit_dir (:obj:`str`, optional):
                Name of the ramp-fit subdirectory, relative to ``redux_path``
                (the ``[rdx] rampfit_dir`` parameter).
            force (:obj:`bool`, optional):
                Re-fit and overwrite an existing, up-to-date preprocessed
                image instead of skipping it.

        Returns:
            `Path`_: The path to the preprocessed image, or None if the frame
            was skipped.
        """
        raise NotImplementedError(
            f'{self.name} is not read out up-the-ramp; '
            'up-the-ramp preprocessing is not supported.')


#    JXP says -- LEAVE THIS HERE FOR NOW. WE MAY NEED IT
#    def mm_per_pix(self, det=1):
#        """
#        Return the spatial scale at the telescope focal plane in mm per
#        pixel at the detector.
#
#        The fratio and diameter of the telescope must be defined.
#
#        Args:
#            det (:obj:`int`, optional):
#                Detector to use for the spectrograph platescale.
#
#        Returns:
#            float: The spatial scale at the telescope focal plane in mm
#            per detector pixel scale.
#
#        Raises:
#            ValueError:
#                Raised if the telescope is undefined, any of the numbers
#                needed for the calculation are not available, or the
#                selected detector is out of range.
#        """
#        if det > self.ndet:
#            raise ValueError('Selected detector out of range; det={0}..{1}.'.format(1,self.ndet))
#        tel_platescale = None if self.telescope is None else self.telescope.platescale()
#        if self.telescope is None or tel_platescale is None or \
#                self.detector[det-1]['platescale'] is None:
#            raise ValueError('Incomplete information to calculate mm per pixel.')
#
#        return self.detector[det-1]['platescale']/tel_platescale

    def get_echelle_angle_files(self):
        """ Pass back the files required
        to run the echelle method of wavecalib

        Returns:
            list: List of files
        """
        raise PypeItError(f'Echelle angle files not ready for {self.name}')

    def order_platescale(self, order_vec, binning=None):
        """
        Return the platescale for each echelle order.

        This routine is only defined for echelle spectrographs, and it is
        undefined in the base class.

        Args:
            order_vec (`numpy.ndarray`_):
                The vector providing the order numbers.
            binning (:obj:`str`, optional):
                The string defining the spectral and spatial binning.

        Returns:
            `numpy.ndarray`_: An array with the platescale for each order
            provided by ``order``.
        """
        pass

    @property
    def norders(self):
        """
        Number of orders for this spectograph. Should only defined for
        echelle spectrographs, and it is undefined for the base class.
        """
        return None

    def check_disperser(self):
        """
        Ensure that the disperser is defined.
        """
        if self.dispname is None:
            raise PypeItError('Disperser used for observations is required.  Reinit with an example '
                       'science frame.')

    @property
    def order_spat_pos(self):
        """ Return the expected spatial position of each echelle order.

        This is for fixed-format echelle spectrographs (e.g. X-Shooter)
        And is measured 1/2 way up the chip (spectral)
        and in normalized units (0-1)

        Returns:
            `numpy.ndarray`_: An array with values. 
            The length of the provided array much 
            match self.norders
        """
        return None

    @property
    def order_spat_width(self):
        """
        Return the expected spatial width of each echelle order.

        This is only used for fixed-format echelle spectrographs, to set the
        width of orders inserted by ``add_missed_orders``.  If None (the
        default), the widths of missed orders are instead predicted from a fit
        to the widths of the detected orders.

        Returns
        -------
        :class:`numpy.ndarray`, None
            The width of each order, measured at the same location and in the
            same normalized units (0-1) as :attr:`order_spat_pos`.  The length
            of the array must match :attr:`norders`.  None if the spectrograph
            does not provide archived order widths.
        """
        return None

    @property
    def orders(self):
        """
        Return the order number for each echelle order.

        Returns:
            `numpy.ndarray`_: An array with values. 
            Order number.  Must have lenght of self.norders
        """
        return None

    @property
    def spec_min_max(self):
        """
        Return the minimum and maximum spectral pixel expected for the
        spectral range of each order.
        """
        return None

    @property
    def dloglam(self):
        """
        Return the logarithmic step in wavelength for output spectra.
        """
        return None

    @property
    def loglam_minmax(self):
        """
        Return the base-10 logarithm of the first and last wavelength for
        ouput spectra.
        """
        return None

    # TODO : This code needs serious work.  e.g. eliminate the try/except
    def slit_minmax(self, slit_spat_pos, binspectral=1):
        """
        Adjust the minimum and maximum spectral pixel expected for the
        spectral range of each echelle order by accounting for the spectral
        binning.

        Args:
            slit_spat_pos (:obj:`float`, `numpy.ndarray`_):
                Spatial position of each slit/order normalized by the full
                spatial extent of the detector.
            binspectral (:obj:`int`, optional):
                Number of pixels binned in the spectral direction.

        Returns:
            `numpy.ndarray`_: The minimum and maximum (binned) pixel that
            includes the valid spectra of each slit/order.
        """
        if self.spec_min_max is None:
            try:
                nslit = len(slit_spat_pos)
            except TypeError:
                nslit = 1
            return np.vstack((np.asarray([-np.inf]*nslit), np.asarray([np.inf]*nslit)))

        else:
            try:
                iorder = [np.argmin(np.abs(slit-self.order_spat_pos)) for slit in slit_spat_pos]
            except TypeError:
                iorder = np.argmin(np.abs(slit_spat_pos-self.order_spat_pos))
            return self.spec_min_max[:, iorder]/binspectral
    
    def spec1d_match_spectra(self, sobjs):
        """
        Match up slits in a :class:`~pypeit.specobjs.SpecObjs` object.

        This typically done across multiple detectors; see
        :func:`pypeit.specrographs.keck_deimos.spec1d_match_spectra`.

        Args:
            sobjs (:class:`~pypeit.specobjs.SpecObjs`):
                Spec1D objects

        Returns:
            :obj:`tuple`: Arrays that provide the indices of slits matched
            across multiple detectors.
        """
        raise PypeItError(f'Method to match slits across detectors not defined for {self.name}')

    def tweak_standard(self, wave_in, counts_in, counts_ivar_in, gpm_in, meta_table,
                       trim_std_pixs=None, log10_blaze_function=None):
        """
        This routine is for performing instrument/disperser specific tweaks to standard stars so that sensitivity
        function fits will be well behaved. For example, masking second order light. For instruments that don't
        require such tweaks it will just return the inputs, but for instruments that do this function is overloaded
        with a method that performs the tweaks.

        Parameters
        ----------
        wave_in: `numpy.ndarray`_
            Input standard star wavelengths (:obj:`float`, ``shape = (nspec,)``)
        counts_in: `numpy.ndarray`_
            Input standard star counts (:obj:`float`, ``shape = (nspec,)``)
        counts_ivar_in: `numpy.ndarray`_
            Input inverse variance of standard star counts (:obj:`float`, ``shape = (nspec,)``)
        gpm_in: `numpy.ndarray`_
            Input good pixel mask for standard (:obj:`bool`, ``shape = (nspec,)``)
        meta_table: :obj:`dict`
            Table containing metadata that is slupred from the :class:`~pypeit.specobjs.SpecObjs`
            object.  See :meth:`~pypeit.specobjs.SpecObjs.unpack_object` for the
            contents of this table.
        trim_std_pixs: :obj:`list` or :obj:`tuple`, optional
            List or tuple of two integers specifying the number of pixels to
            trim from the start and end of the standard star spectrum. If None,
            no trimming is applied. Default=None.
        log10_blaze_function: `numpy.ndarray`_ or None
            Input blaze function to be tweaked, optional. Default=None.

        Returns
        -------
        wave_out: `numpy.ndarray`_
            Output standard star wavelengths (:obj:`float`, ``shape = (nspec,)``)
        counts_out: `numpy.ndarray`_
            Output standard star counts (:obj:`float`, ``shape = (nspec,)``)
        counts_ivar_out: `numpy.ndarray`_
            Output inverse variance of standard star counts (:obj:`float`, ``shape = (nspec,)``)
        gpm_out: `numpy.ndarray`_
            Output good pixel mask for standard (:obj:`bool`, ``shape = (nspec,)``)
        log10_blaze_function_out: `numpy.ndarray`_ or None
            Output blaze function after being tweaked.
        """
        wave_out = wave_in.copy()
        counts_out = counts_in.copy()
        counts_ivar_out = counts_ivar_in.copy()
        gpm_out = gpm_in.copy()
        log10_blaze_function_out = log10_blaze_function.copy() if log10_blaze_function is not None else None

        if trim_std_pixs is not None:
            # make sure that the trim_pixs is a list of 2 integers
            if not isinstance(trim_std_pixs, (list, tuple)) or len(trim_std_pixs) != 2:
                raise PypeItError("trim_std_pixs must be a list or tuple of two integers.")
            # Mask the first and last trim_std_pixs pixels
            s = int(trim_std_pixs[0])
            e = int(trim_std_pixs[1])
            trim_gpm = np.zeros_like(wave_out, dtype=bool)
            trim_gpm[s:-e] = True

            # Set the wave, counts, gpm, inverse variance and log10 blaze to zero in the masked pixels
            log.info('Trimming standard star spectrum by {:d} pixels at the start and {:d} pixels at the end.'.format(s, e))
            wave_out = wave_out* trim_gpm
            counts_out = counts_out * trim_gpm
            counts_ivar_out = counts_ivar_out * trim_gpm
            gpm_out = gpm_out & trim_gpm
            if log10_blaze_function_out is not None:
                log10_blaze_function_out = log10_blaze_function_out * trim_gpm

        return wave_out, counts_out, counts_ivar_out, gpm_out, log10_blaze_function_out

    def second_order_onset(self, dispname):
        """
        The wavelength above which the first-order spectrum can be contaminated
        by second-order light.

        Overload this method for the spectrographs that are known to have
        second-order light.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the disperser

        Returns
        -------
        onset : :obj:`float`
            Wavelength in Angstrom, or None if no second-order light is known
            for this disperser.
        """
        return None

    def second_order_ratio(self, dispname, wave):
        """
        The second-order light of a disperser, relative to its first-order
        light.

        Overload this method for the dispersers whose second-order light has
        been measured.  This is needed to subtract the second-order light from
        datacubes; see :func:`~pypeit.core.datacube.second_order_light`.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the disperser
        wave : :obj:`float`, :obj:`numpy.ndarray`
            First-order wavelengths in Angstrom

        Returns
        -------
        wave2 : :obj:`float`, :obj:`numpy.ndarray`
            Wavelength of the second-order light that falls on each first-order
            wavelength.  None if this has not been measured.
        ratio : :obj:`float`, :obj:`numpy.ndarray`
            The second-order counts per Angstrom at ``wave``, divided by the
            first-order counts per Angstrom at ``wave2``.  None if this has not
            been measured.
        """
        return None, None

    def warnings_coadd_datacube(
        self, dispname, cube_range, data_range, voxel_size, sens_range=None, line_range=None,
        second_order_range=None
    ):
        """
        Check the datacubes made by ``pypeit_coadd_datacube``, and list
        anything that the user should be aware of.

        The checks performed here are common to all spectrographs: the range of
        the datacube is compared to the range of the data, of the sensitivity
        function, and of the arc lines used for the wavelength solution.
        Overload this method to add checks that are specific to a spectrograph.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the disperser
        cube_range : :obj:`dict`
            The minimum and maximum of the ``wave`` (Angstrom), ``ra`` and
            ``dec`` (degrees) of the datacube.  Any of these can be missing;
            e.g., datacubes at the native sampling always include the full
            field of view.
        data_range : :obj:`dict`
            The same as ``cube_range``, for all of the data.
        voxel_size : :obj:`dict`
            The size of the voxels in each dimension, with the same keys and
            units as ``cube_range``.
        sens_range : :obj:`dict`, optional
            The minimum and maximum wavelength (Angstrom) of each sensitivity
            function; the keys are the names of the files.  If None, the
            datacubes are not flux calibrated.
        line_range : :obj:`tuple`, optional
            The minimum and maximum wavelength (Angstrom) of the arc lines used
            for the wavelength solution.  If None, this is not known.
        second_order_range : :obj:`tuple`, optional
            The minimum and maximum wavelength (Angstrom) at which the
            second-order light has been subtracted from the datacube.  If None,
            it has not been subtracted.

        Returns
        -------
        messages : :obj:`list`
            The warnings (:obj:`str`).  An empty list if there are none.
        """
        messages = []

        # Field of view
        for key, name in [('ra', 'RA'), ('dec', 'Dec')]:
            if key not in cube_range:
                continue
            (cube_min, cube_max), (data_min, data_max) = cube_range[key], data_range[key]
            tol = 2 * voxel_size[key]
            # Convert to arcsec on the sky
            scale = 3600.0
            if key == 'ra':
                scale *= np.cos(np.radians(np.mean(data_range['dec'])))
            beyond = max(data_min - cube_min, cube_max - data_max)
            if beyond > tol:
                messages += [
                    f'The {name} range of the datacube ({cube_min:.6f} to {cube_max:.6f} deg) is '
                    f'larger than that of the data ({data_min:.6f} to {data_max:.6f} deg), by up '
                    f'to {beyond * scale:.1f} arcsec.  The voxels without data are masked.'
                ]
            missing = max(cube_min - data_min, data_max - cube_max)
            if missing > tol:
                messages += [
                    f'The {name} range of the datacube ({cube_min:.6f} to {cube_max:.6f} deg) is '
                    f'smaller than that of the data ({data_min:.6f} to {data_max:.6f} deg).  Up '
                    f'to {missing * scale:.1f} arcsec of the data are not in the datacube.'
                ]

        if 'wave' not in cube_range:
            return messages

        # Wavelengths without data
        (cube_min, cube_max), (data_min, data_max) = cube_range['wave'], data_range['wave']
        if max(data_min - cube_min, cube_max - data_max) > 0.05 * (data_max - data_min):
            messages += [
                f'The wavelength range of the datacube ({cube_min:.1f}-{cube_max:.1f} Angstrom) '
                f'is larger than that of the data ({data_min:.1f}-{data_max:.1f} Angstrom).  The '
                'voxels without data are masked.'
            ]

        wave_min, wave_max = max(cube_min, data_min), min(cube_max, data_max)
        if wave_min >= wave_max:
            # There are no data in the datacube
            return messages

        # Wavelengths that cannot be flux calibrated
        if sens_range is not None:
            tol = 2 * voxel_size['wave']
            for name, (sens_min, sens_max) in sens_range.items():
                if sens_min <= wave_min + tol and sens_max >= wave_max - tol:
                    continue
                used = max(min(sens_max, wave_max) - max(sens_min, wave_min), 0.0)
                messages += [
                    f'Only {sens_min:.1f}-{sens_max:.1f} Angstrom can be flux calibrated with the '
                    f'sensitivity function {name}, but the datacube covers {wave_min:.1f}-'
                    f'{wave_max:.1f} Angstrom.  The other voxels '
                    f'({100 * (1 - used / (wave_max - wave_min)):.0f}% of the wavelength range) '
                    'are MASKED.'
                ]
            wave_min = max(wave_min, min(rng[0] for rng in sens_range.values()))
            wave_max = min(wave_max, max(rng[1] for rng in sens_range.values()))

        # Wavelengths far beyond the arc lines (ignoring the masked voxels): more
        # than 20% of the range of these lines.  Most datacubes extend a little
        # beyond the arc lines, which is not a concern.
        if line_range is not None:
            line_min, line_max = line_range
            if max(line_min - wave_min, wave_max - line_max) > 0.2 * (line_max - line_min):
                messages += [
                    'The wavelength solution is based on arc lines between '
                    f'{line_min:.1f} and {line_max:.1f} Angstrom, but the datacube covers '
                    f'{wave_min:.1f}-{wave_max:.1f} Angstrom.  The wavelengths far beyond the arc '
                    'lines are extrapolated, and may not be reliable.'
                ]

        return messages

    def calc_pattern_freq(self, frame, rawdatasec_img, oscansec_img, hdu):
        """
        Calculate the pattern frequency using the overscan region that covers
        the overscan and data sections. Using a larger range allows the
        frequency to be pinned down with high accuracy.

        Parameters
        ----------
        frame : `numpy.ndarray`_
            Raw data frame to be used to estimate the pattern frequency.
        rawdatasec_img : `numpy.ndarray`_
            Array the same shape as ``frame``, used as a mask to identify the
            data pixels (0 is no data, non-zero values indicate the amplifier
            number).
        oscansec_img : `numpy.ndarray`_
            Array the same shape as ``frame``, used as a mask to identify the
            overscan pixels (0 is no data, non-zero values indicate the
            amplifier number).
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file.

        Returns
        -------
        patt_freqs : :obj:`list`
            List of pattern frequencies.
        """
        log.warning(f"Pattern noise removal is not implemented for spectrograph {self.name}")
        return []

    def scattered_light_archive(self, binning, dispname):
        """ Archival model parameters for the scattered light. These are based on best fits to currently available data.

        Parameters
        ----------
        binning : :obj:`str`, optional
            Comma-separated binning along the spectral and spatial directions; e.g., ``2,1``
        dispname : :obj:`str`, optional
            Name of the disperser

        Returns
        -------
        x0 : `numpy.ndarray`_
            A 1D array containing the best-fitting model parameters
        bounds : :obj:`tuple`
            A tuple of two elements, containing two `numpy.ndarray`_ of the same length as x0. These
            two arrays contain the lower (first element of the tuple) and upper (second element of the tuple)
            bounds to consider on the scattered light model parameters.
        """
        # Grab the binning for convenience
        specbin, spatbin = parse.parse_binning(binning)

        log.warning(f"Initial scattered light model parameters have not been setup for grating {dispname} of {self.name}")
        x0 = np.array([200/specbin, 100/spatbin,  # Gaussian kernel widths
                       200/specbin, 100/spatbin,  # Lorentzian kernel widths
                       0.0/specbin, 0.0/spatbin,  # pixel offsets
                       1.0,  # Zoom factor
                       0.0,  # kernel angle
                       0.0,  # Relative kernel scale (>1 means the kernel is more Gaussian, >0 but <1 makes the profile more lorentzian)
                       0.1, 0.0, 0.0, 0.0])  # Polynomial terms

        # Now set the bounds of the fitted parameters
        bounds = ([1, 1, 1, 1, -200/specbin, -200/spatbin, 0, -2*np.pi, 0.0, -10, -10, -10, -10],
                  [600/specbin, 600/spatbin, 600/specbin, 600/spatbin, 200/specbin, 200/spatbin, 2, 2*np.pi, 1000.0, 10, 10, 10, 10])

        # Return the best-fitting archival parameters and the bounds
        return x0, bounds

    def __repr__(self):
        """Return a string representation of the instance."""
        txt = '<{:s}: '.format(self.__class__.__name__)
        txt += ' spectrograph={:s},'.format(self.name)
        txt += ' telescope={:s},'.format(self.telescope['name'])
        txt += ' pypeline={:s},'.format(self.pypeline)
        txt += '>'
        return txt

    # ------------------------------------------------------------------
    # Quicklook viewer (pypeit_qlview) hooks
    #
    # These methods are only used by the quicklook viewer in
    # pypeit/display/qlview; they are never called by the reduction pipeline.
    # They must not modify the state of the instance.
    # ------------------------------------------------------------------

    qlview_supported = False
    """
    Flag that this spectrograph is offered in the quicklook viewer's
    (``pypeit_qlview``) instrument selector.  Distinct from
    :attr:`ql_supported`, which applies to ``pypeit_ql``.
    """

    qlview_label = None
    """
    Name shown for this spectrograph in the quicklook viewer's instrument
    selector.  If None, the viewer uses :attr:`name`.
    """

    def qlview_raw_columns(self):
        """
        Instrument-specific columns shown for raw files in the quicklook viewer.

        The viewer adds its own file-system columns (type icon, file name, and
        modification time) around these; see
        :func:`pypeit.display.qlview.spectrograph_support.build_columns`.

        Returns:
            :obj:`list`: List of ``(display_name, key)`` tuples, where ``key``
            is a key in the dictionary returned by :func:`qlview_raw_info`.
        """
        return []

    def qlview_raw_info(self, hdr):
        """
        Read the quicklook-viewer raw-file column values from a primary header.

        Args:
            hdr (`astropy.io.fits.Header`_):
                Primary header of a raw file.

        Returns:
            :obj:`dict`: Mapping of each ``key`` in :func:`qlview_raw_columns`
            to its display value.  Missing header keywords should give
            ``'N/A'``, not raise an exception.
        """
        return {}

    def qlview_reduced_columns(self):
        """
        Instrument-specific columns shown for calibration directories and
        reduced files in the quicklook viewer.

        Each ``key`` is a PypeIt configuration key (see
        :func:`configuration_keys`), which lets the viewer fill the columns
        for a calibration directory directly from the setup block of its
        ``.pypeit`` file.

        Returns:
            :obj:`list`: List of ``(display_name, key)`` tuples.  By default,
            one column per configuration key.
        """
        return [(key, key) for key in self.configuration_keys()]

    def qlview_reduced_info(self, hdr):
        """
        Read the quicklook-viewer reduced-file column values from a primary
        header.

        Only used for individual reduced FITS files; calibration directories
        are filled from their ``.pypeit`` file by the viewer.

        Args:
            hdr (`astropy.io.fits.Header`_):
                Primary header of a reduced file.

        Returns:
            :obj:`dict`: Mapping of each ``key`` in
            :func:`qlview_reduced_columns` to its display value.
        """
        return {}

    def qlview_display_image(self, raw_path):
        """
        Construct the image of a raw file displayed by the quicklook viewer.

        The image must be in the same coordinate frame as the
        :class:`~pypeit.slittrace.SlitTraceSet` objects produced by the
        reduction, so that slit overlays are registered correctly.  By default,
        the first detector is processed with the ``biasframe`` parameters
        (overscan subtraction, trimming, and re-orientation only).

        Args:
            raw_path (:obj:`str`, `Path`_):
                Path to the raw file.

        Returns:
            `numpy.ndarray`_: 2D image with shape ``(nspec, nspat)``.
        """
        from pypeit.images import buildimage
        par = self.default_pypeit_par()['calibrations']['biasframe']
        img = buildimage.buildimage_fromlist(self, 1, par, [str(raw_path)], mosaic=False)
        return img.image
