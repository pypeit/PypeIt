"""
Module for GTC OSIRIS specific methods.

.. include:: ../include/links.rst
"""
from pathlib import Path

from matplotlib import pyplot as plt
import numpy as np

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy import units, wcs

from pypeit import log
from pypeit import PypeItError
from pypeit import telescopes
from pypeit import utils
from pypeit.core import parse
from pypeit.core import framematch
from pypeit.core import meta
from pypeit.spectrographs import spectrograph
from pypeit.images import detector_container
from pypeit.par import parset

from IPython import embed


class GTCOSIRISPlusSpectrograph(spectrograph.Spectrograph):
    """
    Child of Spectrograph to handle GTC/OSIRIS specific code
    """
    ndet = 1
    name = 'gtc_osiris_plus'
    telescope = telescopes.GTCTelescopePar()
    camera = 'OSIRIS'
    url = 'http://www.gtc.iac.es/instruments/osiris/'
    header_name = 'OSIRIS'
    supported = True
    comment = 'See :doc:`gtc_osiris`'

    def __init__(self):
        super().__init__()

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

        Detector data from `here
        <http://www.gtc.iac.es/instruments/osiris/>`__.

        Args:
            det (:obj:`int`):
                1-indexed detector number.
            hdu (`astropy.io.fits.HDUList`_, optional):
                The open fits file with the raw image of interest.  If not
                provided, frame-dependent parameters are set to a default.

        Returns:
            :class:`~pypeit.images.detector_container.DetectorContainer`:
            Object with the detector metadata.
        """
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')
        gain = 1.90 if hdu is None else self.get_headarr(hdu)[0]['GAIN']
        ronoise = 4.3 if hdu is None else self.get_headarr(hdu)[0]['RDNOISE']

        # Detector 1
        detector_dict1 = dict(
            binning         = binning,
            det             = 1,
            dataext         = 0,
            specaxis        = 1,
            specflip        = True,
            spatflip        = False,
            platescale      = 0.125,  # arcsec per pixel
            darkcurr        = 5.0,  #e-/hr/pixel
            saturation      = 65535, # ADU
            nonlinear       = 0.95,
            mincounts       = -1e10,
            numamplifiers   = 1,
            gain            = np.atleast_1d([gain]),
            ronoise         = np.atleast_1d([ronoise]),
            datasec         = np.atleast_1d('[180:4112,50:4096]'),
            oscansec        = np.atleast_1d('[180:4112,8:46]')  # Trim down the oscansec - looks like some bad pixels
            )

        detectors = [detector_dict1]
        # Return
        return detector_container.DetectorContainer(**detectors[det-1])


    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        # Ignore PCA
        par['calibrations']['slitedges']['sync_predict'] = 'nearest'
        par['calibrations']['slitedges']['bound_detector'] = True

        # Set pixel flat combination method
        par['calibrations']['pixelflatframe']['process']['combine'] = 'median'
        # Wavelength calibration methods
        par['calibrations']['wavelengths']['method'] = 'full_template'
        par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI','ArI']
        par['calibrations']['wavelengths']['reid_cont_sub'] = False

        # Set the default exposure time ranges for the frame typing
        par['scienceframe']['exprng'] = [90, None]
        par['calibrations']['biasframe']['exprng'] = [None, 0.001]
        par['calibrations']['darkframe']['exprng'] = [999999, None]     # No dark frames
        par['calibrations']['pinholeframe']['exprng'] = [999999, None]  # No pinhole frames
        par['calibrations']['arcframe']['exprng'] = [None, None]  # Long arc exposures
        par['calibrations']['standardframe']['exprng'] = [None, 300]
        # Multiple arcs with different lamps, so can't median combine nor clip, also need to remove continuum
        par['calibrations']['arcframe']['process']['clip'] = False
        par['calibrations']['arcframe']['process']['combine'] = 'mean'
        par['calibrations']['arcframe']['process']['subtract_continuum'] = True
        par['calibrations']['tiltframe']['process']['clip'] = False
        par['calibrations']['tiltframe']['process']['combine'] = 'mean'
        par['calibrations']['tiltframe']['process']['subtract_continuum'] = True

        # Increase the wave tilts order, given the longish slit
        par['calibrations']['tilts']['spat_order'] = 5
        par['calibrations']['tilts']['spec_order'] = 5

        # Only extract one object per standard frame
        par['reduce']['findobj']['maxnumber_std'] = 1

        # Turn off the 2D fit - this seems to be giving bad results for OSIRIS
        par['reduce']['skysub']['no_poly'] = True

        # Don't extrapolate the sensitivity function for the low resolution gratings
        # Sensitivity function parameters
        par['sensfunc']['extrap_blu'] = 0.0
        par['sensfunc']['extrap_red'] = 0.0
        par['fluxcalib']['extrap_sens'] = True
        par['sensfunc']['algorithm'] = 'IR'
        par['sensfunc']['polyorder'] = 13
        par['sensfunc']['IR']['maxiter'] = 2
        par['sensfunc']['IR']['telgridfile'] = 'TellPCA_3000_26000_R10000.fits'
        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        self.meta = {}
        # Required (core)
        self.meta['ra'] = dict(ext=0, card='RA')
        self.meta['dec'] = dict(ext=0, card='DEC')
        self.meta['target'] = dict(ext=0, card='object')
        self.meta['idname'] = dict(ext=0, card='obsmode')
        self.meta['decker'] = dict(ext=0, card='MASKNAME')
        self.meta['binning'] = dict(card=None, compound=True)
        self.meta['detector'] = dict(ext=0, card='detector')
        self.meta['mjd'] = dict(ext=0, card='MJD-OBS')
        self.meta['exptime'] = dict(ext=0, card='EXPTIME')
        self.meta['airmass'] = dict(ext=0, card='AIRMASS')
        self.meta['dispname'] = dict(ext=0, card='GRISM')
        self.meta['datasec'] = dict(ext=0, card='DETSIZE')
        self.meta['dichroic'] = dict(ext=0, card='FILTER1')
        self.meta['instrument'] = dict(ext=0, card='INSTRUME')
        self.meta['slitwid'] = dict(card=None, compound=True)
        # The raw headers do not record the parallactic angle; it is computed
        # (see compound_meta)
        self.meta['parangle'] = dict(card=None, compound=True, required=False)

    def compound_meta(self, headarr, meta_key):
        """
        Methods to generate metadata requiring interpretation of the header
        data, instead of simply reading the value of a header card.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects.
            meta_key (:obj:`str`):
                Metadata keyword to construct.

        Returns:
            object: Metadata value read from the header(s).
        """
        if meta_key == 'binning':
            binspatial, binspec = parse.parse_binning(headarr[0]['CCDSUM'])
            binning = parse.binning2string(binspec, binspatial)[::-1]
            return binning
        elif meta_key == 'pressure':
            try:
                return headarr[0]['PRESSURE']  # Must be in astropy.units.mbar
            except KeyError:
                log.warning("Pressure is not in header")
                log.info("The default pressure will be assumed: 611 mbar")
                return 611.0
        elif meta_key == 'temperature':
            try:
                return headarr[0]['TAMBIENT']  # Must be in astropy.units.deg_C
            except KeyError:
                log.warning("Temperature is not in header")
                log.info("The default temperature will be assumed: 1.5 deg C")
                return 1.5
        elif meta_key == 'humidity':
            try:
                return headarr[0]['HUMIDITY']
            except KeyError:
                log.warning("Humidity is not in header")
                log.info("The default relative humidity will be assumed: 20 %")
                return 20.0
        elif meta_key == 'parangle':
            # The raw OSIRIS headers do not record the parallactic angle, so
            # compute it (in radians) at the midpoint of the exposure.  The
            # exposure start is taken from DATE-OBS, which matches the shutter
            # opening (OPENTIME) and the LST card; MJD-OBS is ~36 s later than
            # both.
            return self.compute_parangle(headarr, obstime=Time(headarr[0]['DATE-OBS']))
        elif meta_key == 'obstime':
            return Time(headarr[0]['DATE-OBS'])
        elif meta_key == 'gain':
            return headarr[0]['GAIN']
        elif meta_key == 'slitwid':
            if self.name == "gtc_maat":
                # Step between the slices on the sky, measured with the
                # atmospheric dispersion at high airmass, the dithers of a star,
                # and the images of SN2025wny (0.313 +/- 0.002 arcsec).
                return 0.313 / 3600.0
            elif self.name == "gtc_osiris_plus":
                return headarr[0]['SLITW']/3600.0   # Convert slit width from arcseconds to degrees
            else:
                raise PypeItError("Could not determine slit width from header information")

    def get_meta_value(self, inp, meta_key, **kwargs):
        """
        Return the value of a metadata keyword; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.get_meta_value`.

        For files written by PypeIt (e.g., spec2d files), the base class
        returns the value in the header.  Here, the airmass, the parallactic
        angle, and the slit width are computed again from the cards of the raw
        frame (if they are computed for this spectrograph; see
        :func:`compound_meta`).  This is needed because (1) the ``AIRMASS``
        card of the raw frame is the value at the start of the exposure, and
        it is copied to the spec2d files; and (2) the values in spec2d files
        written by previous versions are out of date.

        Parameters
        ----------
        inp : :obj:`str`, :class:`astropy.io.fits.Header`, :obj:`list`
            The file name, header, or list of headers.
        meta_key : :obj:`str`, :obj:`list`
            The metadata keyword(s).
        **kwargs
            Passed to the base class.

        Returns
        -------
        value : object
            The metadata value(s).
        """
        if (
            meta_key in ['airmass', 'parangle', 'slitwid']
            and self.meta[meta_key].get('compound', False)
            and isinstance(inp, (fits.Header, list))
        ):
            headarr = [inp] if isinstance(inp, fits.Header) else inp
            if headarr[0].get('PIPELINE', '').strip() == 'PYPEIT':
                return self.compound_meta(headarr, meta_key)
        return super().get_meta_value(inp, meta_key, **kwargs)

    def configuration_keys(self):
        """
        Return the metadata keys that define a unique instrument
        configuration.

        This list is used by :class:`~pypeit.metadata.PypeItMetaData` to
        identify the unique configurations among the list of frames read
        for a given reduction.

        Returns:
            :obj:`list`: List of keywords of data pulled from file headers
            and used to constuct the :class:`~pypeit.metadata.PypeItMetaData`
            object.
        """
        return ['dispname', 'decker', 'binning']

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        Returns:
            :obj:`list` : The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        return super().pypeit_file_keys() + ['idname']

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
        return ['GRISM', 'MASKNAME', 'CCDSUM', 'obsmode']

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
        """
        good_exp = framematch.check_frame_exptime(fitstbl['exptime'], exprng)
        target = np.char.lower(fitstbl['target'])
        is_arc = np.char.find(target, 'arclamp') != -1
        is_flat = np.char.find(target, 'spectralflat') != -1
        if ftype in ['science', 'standard']:
            is_bias = np.char.find(target, 'bias') != -1
            return good_exp & np.logical_not(is_arc | is_flat | is_bias)
        if ftype in ['arc', 'tilt']:
            return good_exp & is_arc
        if ftype in ['pixelflat', 'trace', 'illumflat']:
            return good_exp & is_flat
        if ftype == 'bias':
            return good_exp & (target == 'bias')

        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)

    def config_independent_frames(self):
        """
        Define frame types that are independent of the fully defined
        instrument configuration.

        Bias and dark frames are considered independent of a configuration.
        Standards are assigned to the correct configuration frame group by
        grism (i.e. ignoring that they are taken with a wider slit).
        See :func:`~pypeit.metadata.PypeItMetaData.set_configurations`.

        Returns:
            :obj:`dict`: Dictionary where the keys are the frame types that
            are configuration independent and the values are the metadata
            keywords that can be used to assign the frames to a configuration
            group.
        """
        return {'standard': 'dispname', 'bias': 'binning', 'dark': 'binning'}

    def config_specific_par(
            self,
            inp:str|list|Path|fits.Header|Table,
            inp_par:parset.ParSet|None=None
        ) -> parset.ParSet:
        """
        Modify the PypeIt parameters to hard-wired values used for
        specific instrument configurations.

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
        # Start with instrument-wide parameters
        par = super().config_specific_par(inp, inp_par=inp_par)

        # Adjust parameters based on grating and idname
        grating = self.get_meta_value(inp, 'dispname')
        idname = self.get_meta_value(inp, 'idname')

        if idname == 'OsirisMOS':
            par['reduce']['findobj']['find_trim_edge'] = [1,1]
            par['calibrations']['slitedges']['sync_predict'] = 'pca'
            par['calibrations']['slitedges']['det_buffer'] = 1
        elif idname == 'OsirisLongSlitSpectroscopy':
            # Do not tweak the slit edges for longslit
            par['calibrations']['flatfield']['tweak_slits'] = False

        # Wavelength calibration and setup-dependent parameters
        match grating:
            case 'R300B':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R300B.fits'
                par['reduce']['findobj']['find_min_max'] = [750, 2051]
                par['calibrations']['slitedges']['det_min_spec_length'] = 0.25
                par['calibrations']['slitedges']['fit_min_spec_length'] = 0.25
                par['calibrations']['slitedges']['smash_range'] = [0.38, 0.62]
                par['calibrations']['flatfield']['slit_illum_finecorr'] = False
                par['reduce']['cube']['wave_min'] = 3600.0
                par['reduce']['cube']['wave_max'] = 7200.0
                # The sensitivity function covers 3400-9400 Angstrom (see
                # standard_wave_limits), so it needs a higher order
                par['sensfunc']['polyorder'] = 18
            case 'R300R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R300R.fits'
                par['reduce']['findobj']['find_min_max'] = [750, 2051]
                par['calibrations']['slitedges']['det_min_spec_length'] = 0.25
                par['calibrations']['slitedges']['fit_min_spec_length'] = 0.25
                par['calibrations']['slitedges']['smash_range'] = [0.38, 0.62]
                par['calibrations']['flatfield']['slit_illum_finecorr'] = False
                par['reduce']['cube']['wave_min'] = 4800.0
                par['reduce']['cube']['wave_max'] = 10000.0
            case 'R500B':
                par['calibrations']['wavelengths']['lamps'] = ['HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R500B.fits'
                par['reduce']['findobj']['find_min_max'] = [500, 2051]
                par['reduce']['cube']['wave_min'] = 3600.0
                par['reduce']['cube']['wave_max'] = 7200.0
            case 'R500R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R500R.fits'
                par['reduce']['findobj']['find_min_max'] = [450, 2051]
                par['reduce']['cube']['wave_min'] = 4800.0
                par['reduce']['cube']['wave_max'] = 10000.0
            case 'R1000B':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R1000B.fits'
            case 'R1000R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R1000R.fits'
            case "OPEN":  # TODO :: Before merging, remove this hacked option?
                # This is GRISMLESS, which is a special case. By default we will pretend to use the R1000R calibrations for this.
                par['calibrations']['wavelengths']['lamps'] = ['XeI', 'HgI', 'NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R1000R.fits'
            case 'R2000B':
                par['calibrations']['wavelengths']['fwhm'] = 15.0
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2000B.fits'
            case 'R2500U':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500U.fits'
                par['calibrations']['wavelengths']['nsippet'] = 1
            case 'R2500V':
                par['calibrations']['wavelengths']['lamps'] = ['HgI','NeI','XeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500V.fits'
            case 'R2500R':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500R.fits'
            case 'R2500I':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','XeI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500I.fits'
                par['sensfunc']['algorithm'] = 'IR'
                par['sensfunc']['IR']['telgridfile'] = "TellPCA_3000_26000_R10000.fits"
            case _:
                log.warning('gtc_osiris.py: template arc missing for this grism! Trying holy-grail...')
                par['calibrations']['wavelengths']['method'] = 'holy-grail'

        # Return
        return par

    def bpm(self, filename, det, shape=None, msbias=None):
        """
        Generate a default bad-pixel mask.

        Even though they are both optional, either the precise shape for
        the image (``shape``) or an example file that can be read to get
        the shape (``filename`` using :func:`get_image_shape`) *must* be
        provided.

        Args:
            filename (:obj:`str` or None):
                An example file to use to get the image shape.
            det (:obj:`int`):
                1-indexed detector number to use when getting the image
                shape from the example file.
            shape (tuple, optional):
                Processed image shape
                Required if filename is None
                Ignored if filename is not None
            msbias (`numpy.ndarray`_, optional):
                Processed bias frame used to identify bad pixels. **This is
                ignored for KCWI.**

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  All values are set to
            0.
        """
        # Call the base-class method to generate the empty bpm; msbias is always set to None.
        bpm_img = super().bpm(filename, det, shape=shape, msbias=None)

        # Extract some header info
        head0 = fits.getheader(filename, ext=0)
        binning = self.get_meta_value([head0], 'binning')

        log.warning("Bad pixel mask is not available for det={0:d} binning={1:s}".format(det, binning))
        # Construct a list of the bad columns
        bc = []
        # TODO :: Add BPM

        # Apply these bad columns to the mask
        for bb in range(len(bc)):
            bpm_img[bc[bb][2]:bc[bb][3] + 1, bc[bb][0]:bc[bb][1] + 1] = 1

        return bpm_img

    def parse_spec_header(self, header):
        """
        Parses an input header for key spectrograph items.

        Parameters
        ----------
        header : :class:`astropy.io.fits.Header`
            Fits header read from a file.

        Returns
        -------
        spec_dict : :obj:`dict`
            Dictionary with the metadata read from ``header``.
        """
        spec_dict = super().parse_spec_header(header)
        # Has the second-order light already been subtracted?  See
        # SlicerIFUCoAdd3D.subtract_second_order
        if 'SECORDER' in header:
            spec_dict['SECORDER'] = header['SECORDER']
        return spec_dict

    def second_order_onset(self, dispname):
        """
        The wavelength above which the first-order spectrum can be contaminated
        by second-order light.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the grism

        Returns
        -------
        onset : :obj:`float`
            Wavelength in Angstrom, or None if no second-order light is known
            for this grism.
        """
        if 'R300B' in dispname or 'R500B' in dispname:
            return 6500.0
        if 'R1000B' in dispname:
            return 6300.0
        # The red grisms have an order-sorting filter, which blocks the light
        # below ~4800 Angstrom
        if 'R300R' in dispname or 'R500R' in dispname:
            return 9300.0
        if 'R1000R' in dispname:
            return 9100.0
        return None

    def second_order_ratio(self, dispname, wave):
        r"""
        The second-order light of a grism, relative to its first-order light.

        Light with a wavelength :math:`\lambda_2` is also diffracted in second
        order, where it falls on the first-order light with a wavelength
        :math:`\lambda_1`.  If :math:`C(\lambda)` are the first-order counts
        per Angstrom, the second-order counts per Angstrom at
        :math:`\lambda_1` are :math:`f(\lambda_1) C(\lambda_2)`, where
        :math:`f` is the ratio returned by this function.  Both orders come
        from the same photons, so that this ratio is a property of the grism:
        it does not depend on the target, the atmosphere, or the optics in
        front of the grism (a long slit or MAAT).

        The measurements use the HgAr arc frames, in which the Hg lines at 3651,
        4048 and 4360 Angstrom are also seen in second order:

        ======  ==============  =======================  ====================
        Grism   Hg line (A)     Seen again at (A)        Counts, 2nd/1st
        ======  ==============  =======================  ====================
        R300B   3651            7107                     0.99
        R300B   4048            7934                     0.29
        R300B   4360            8577                     0.12
        R1000B  3651            6897                     1.52
        R1000B  4048            7775                     0.49
        ======  ==============  =======================  ====================

        Because of the dispersion of the glass of the grism, the wavelengths are
        smaller than :math:`2\lambda_2`.  These ratios are the same in all
        slices of MAAT and, to 4 percent, in all R1000B frames from 2023 to 2026,
        with MAAT or with a long slit.  Between and beyond the Hg lines, the
        ratio is from the spectra of the standard stars SP0644+375 and
        SP0946+139 (2026-12-03).  For R300B, it also predicts the second-order
        light in the long-slit spectrum of G191-B2B from 2023-02-03, to 7
        percent.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the grism
        wave : :obj:`float`, :obj:`numpy.ndarray`
            First-order wavelengths, :math:`\lambda_1`, in Angstrom

        Returns
        -------
        wave2 : :obj:`float`, :obj:`numpy.ndarray`
            Wavelength, :math:`\lambda_2`, of the second-order light that falls
            on each first-order wavelength.  None if the second-order light of
            this grism has not been measured.
        ratio : :obj:`float`, :obj:`numpy.ndarray`
            The ratio, :math:`f`, defined above.  None if the second-order
            light of this grism has not been measured.
        """
        if 'R300B' in dispname:
            # Polynomials for wave2(x) and ln[counts ratio](y)
            wave_ref = 8000.0
            wave_coeff = [3.667, 482.90, 4079.25]
            ratio_coeff = [0.125, -1.457, -1.092]
        elif 'R1000B' in dispname:
            wave_ref = 7000.0
            wave_coeff = [9.777, 445.18, 3696.905]
            ratio_coeff = [-0.258, -1.547, -0.547]
        else:
            return None, None
        x = (wave - wave_ref) / 1000.0
        wave2 = np.polyval(wave_coeff, x)
        dwave2 = np.polyval(np.polyder(wave_coeff), x) / 1000.0
        y = (wave2 - 4000.0) / 500.0
        return wave2, np.exp(np.polyval(ratio_coeff, y)) * dwave2

    def standard_wave_limits(self, dispname):
        """
        The wavelength range of the standard star spectrum that is used to make
        the sensitivity function.

        Outside this range, the spectrum is (or can be) contaminated by light
        of another order.  For the grisms with a correction for second-order
        light (see :func:`second_order_ratio`), the range includes the
        contaminated wavelengths.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the grism

        Returns
        -------
        wave_blue : :obj:`float`
            Wavelength below which the spectrum is not used (Angstrom)
        wave_red : :obj:`float`
            Wavelength above which the spectrum is not used (Angstrom)
        """
        if 'R300R' in dispname or 'R500R' in dispname:
            return 4800.0, 9300.0
        if 'R300B' in dispname:
            return 3400.0, 9400.0
        if 'R500B' in dispname:
            return 3400.0, 6500.0
        if 'R1000B' in dispname:
            return 3500.0, 7750.0
        if 'R1000R' in dispname:
            # There is second-order light above ~9180 Angstrom.  At 9500
            # Angstrom, it is 72% of the counts of a hot white dwarf, and 47% of
            # those of an F subdwarf.  It cannot be predicted from the same
            # spectrum, because it comes from 4790-5080 Angstrom, which is not
            # on the detector.
            return 0.0, 9100.0
        # Use the full spectrum
        return 0.0, np.inf

    def subtract_second_order(self, dispname, wave, counts, counts_ivar, gpm):
        """
        Subtract the second-order light from the spectrum of a point source.

        The second-order light is predicted from the first-order light in the
        blue part of the same spectrum; see :func:`second_order_ratio`.

        Parameters
        ----------
        dispname : :obj:`str`
            Name of the grism
        wave : :obj:`numpy.ndarray`
            Wavelengths in Angstrom, with shape (nspec,)
        counts : :obj:`numpy.ndarray`
            Counts in each spectral pixel, with shape (nspec,)
        counts_ivar : :obj:`numpy.ndarray`
            Inverse variance of the counts, with shape (nspec,)
        gpm : :obj:`numpy.ndarray`
            Good pixel mask, with shape (nspec,)

        Returns
        -------
        counts_out : :obj:`numpy.ndarray`
            Counts without the second-order light
        counts_ivar_out : :obj:`numpy.ndarray`
            Inverse variance of ``counts_out``
        uncorrected : :obj:`numpy.ndarray`
            Boolean array that selects the contaminated pixels without a
            correction, because the second-order light of this grism has not
            been measured, or because the spectrum does not include the
            wavelengths of the light that arrives there in second order.
        """
        counts_out, counts_ivar_out = counts.copy(), counts_ivar.copy()
        onset = self.second_order_onset(dispname)
        if onset is None:
            return counts_out, counts_ivar_out, np.zeros(wave.shape, dtype=bool)
        uncorrected = wave > onset
        wave2, ratio = self.second_order_ratio(dispname, wave)
        good = gpm & (wave > 0.0) & (counts_ivar > 0.0)
        if wave2 is None or np.sum(good) < 2:
            return counts_out, counts_ivar_out, uncorrected
        correct = uncorrected & (wave2 >= np.min(wave[good])) & (wave2 <= np.max(wave[good]))
        if not np.any(correct):
            return counts_out, counts_ivar_out, uncorrected

        srt = np.argsort(wave[good], kind='stable')
        _wave = wave[good][srt]
        dwave = np.gradient(_wave)
        # Width of the contaminated pixels relative to the pixels at wave2, so
        # that the subtracted counts are the counts in each contaminated pixel
        width = np.interp(wave[correct], _wave, dwave) / np.interp(wave2[correct], _wave, dwave)
        scale = ratio[correct] * width
        counts_out[correct] -= scale * np.interp(wave2[correct], _wave, counts[good][srt])
        var2 = np.interp(wave2[correct], _wave, utils.inverse(counts_ivar[good][srt]))
        counts_ivar_out[correct] = utils.inverse(
            utils.inverse(counts_ivar[correct]) + scale**2 * var2
        )
        return counts_out, counts_ivar_out, uncorrected & np.logical_not(correct)

    def tweak_standard(
        self, wave_in, counts_in, counts_ivar_in, gpm_in, meta_table, trim_std_pixs=None,
        log10_blaze_function=None, debug=False
    ):
        """
        Tweak the spectrum of the standard star before the sensitivity function
        is made.

        Only the wavelength range given by :func:`standard_wave_limits` is used.
        If the second-order light of the grism has been measured, it is
        subtracted from the spectrum (see :func:`subtract_second_order`),
        unless it has already been subtracted from the datacube (``SECORDER``
        in ``meta_table``).  Contaminated pixels without a correction are not
        used.

        Parameters
        ----------
        wave_in : :obj:`numpy.ndarray`
            Wavelengths of the standard star spectrum, with shape (nspec,) or
            (nspec, nspectra)
        counts_in : :obj:`numpy.ndarray`
            Counts of the standard star; same shape as ``wave_in``
        counts_ivar_in : :obj:`numpy.ndarray`
            Inverse variance of the counts; same shape as ``wave_in``
        gpm_in : :obj:`numpy.ndarray`
            Good pixel mask; same shape as ``wave_in``
        meta_table : :obj:`dict`
            Metadata of the spectrum; see
            :func:`~pypeit.specobjs.SpecObjs.unpack_object`.
        trim_std_pixs : :obj:`list`, :obj:`tuple`, optional
            The number of pixels to trim from the start and end of the
            spectrum.  If provided, this replaces the wavelength range of the
            grism.
        log10_blaze_function : :obj:`numpy.ndarray`, optional
            The blaze function; same shape as ``wave_in``
        debug : :obj:`bool`, optional
            Show a plot of the result

        Returns
        -------
        wave_out, counts_out, counts_ivar_out, gpm_out : :obj:`numpy.ndarray`
            The tweaked wavelengths, counts, inverse variance, and good pixel
            mask; same shape as ``wave_in``
        log10_blaze_function_out : :obj:`numpy.ndarray`
            The tweaked blaze function, or None
        """
        dispname = meta_table['DISPNAME']
        wave, counts = wave_in.copy(), counts_in.copy()
        counts_ivar, gpm = counts_ivar_in.copy(), gpm_in.copy()
        wave_blue, wave_red = self.standard_wave_limits(dispname)

        # Correct for second-order light
        onset = self.second_order_onset(dispname)
        if onset is not None and self.second_order_ratio(dispname, onset)[0] is not None:
            subtracted = meta_table.get('SECORDER', False)
            for indx in np.ndindex(wave.shape[1:]):
                # Select one spectrum
                i = (slice(None),) + indx
                new_counts, new_ivar, uncorrected = self.subtract_second_order(
                    dispname, wave[i], counts[i], counts_ivar[i], gpm[i]
                )
                if not subtracted:
                    use = (wave[i] > onset) & (wave[i] < wave_red) & gpm[i] \
                        & np.logical_not(uncorrected)
                    if np.any(use):
                        frac = 1 - np.sum(new_counts[use]) / np.sum(counts[i][use])
                        log.info(
                            'Subtracted the second-order light from the standard star spectrum: '
                            f'{100 * frac:.1f}% of the counts at {np.min(wave[i][use]):.0f}-'
                            f'{np.max(wave[i][use]):.0f} Angstrom.'
                        )
                    counts[i], counts_ivar[i] = new_counts, new_ivar
                if trim_std_pixs is None and np.any(uncorrected):
                    self._mask_uncorrected(wave[i], gpm[i], uncorrected, onset)

            if not subtracted:
                self._second_order_advice(meta_table['AIRMASS'], onset)

        # If trim_std_pixs is provided, use the base class method to trim the standard star
        if trim_std_pixs is not None:
            return super().tweak_standard(
                wave, counts, counts_ivar, gpm, meta_table, trim_std_pixs=trim_std_pixs,
                log10_blaze_function=log10_blaze_function
            )

        # By setting the wavelengths to zero, we guarantee that the sensitivity
        # function will only be computed over the valid wavelength region.
        # While we could mask, this would still produce a wave_min and wave_max
        # for the zeropoint that includes the bad regions, and the polynomial
        # fits will extrapolate crazily there
        outside = (wave < wave_blue) | (wave > wave_red)
        wave[outside] = 0.0
        counts[outside] = 0.0
        counts_ivar[outside] = 0.0
        gpm[outside] = False
        log10_blaze_function_out = None
        if log10_blaze_function is not None:
            log10_blaze_function_out = log10_blaze_function.copy()
            log10_blaze_function_out[outside] = 0.0

        if debug:
            counts_sigma = np.sqrt(utils.inverse(counts_ivar_in))
            plt.plot(wave_in, counts, color='red', alpha=0.7, label='apodized flux')
            plt.plot(wave_in, counts_in, color='black', alpha=0.7, label='flux')
            plt.plot(wave_in, counts_sigma, color='blue', alpha=0.7, label='error')
            plt.axvline(wave_blue, color='blue')
            plt.axvline(wave_red, color='red')
            plt.legend()
            plt.show()

        return wave, counts, counts_ivar, gpm, log10_blaze_function_out

    @staticmethod
    def _mask_uncorrected(wave, gpm, uncorrected, onset, max_gap=600.0):
        """
        Do not use the contaminated pixels of a standard star spectrum that have
        no correction for second-order light.

        Parameters
        ----------
        wave : :obj:`numpy.ndarray`
            Wavelengths in Angstrom, with shape (nspec,).  Set to zero (in
            place) at the red end of the spectrum, if that is not used.
        gpm : :obj:`numpy.ndarray`
            Good pixel mask, with shape (nspec,).  Edited in place.
        uncorrected : :obj:`numpy.ndarray`
            Selects the contaminated pixels without a correction
        onset : :obj:`float`
            Wavelength above which there is second-order light (Angstrom)
        max_gap : :obj:`float`, optional
            If the gap without a correction is wider than this (Angstrom), the
            red side of the gap is not used, because the polynomial fit of the
            sensitivity function is not reliable within a wide gap.
        """
        gpm[uncorrected] = False
        corrected = (wave > onset) & np.logical_not(uncorrected)
        if np.any(corrected) and np.min(wave[corrected]) - onset <= max_gap:
            log.info(
                'The second-order light of the standard star cannot be predicted at '
                f'{onset:.0f}-{np.min(wave[corrected]):.0f} Angstrom, because the light that '
                'arrives there in second order is not in the spectrum.  These wavelengths are '
                'not used to fit the sensitivity function.'
            )
            return
        log.warning(
            'The second-order light of the standard star cannot be corrected, because its '
            'spectrum does not cover the wavelengths of the light that arrives in second order.  '
            f'The spectrum above {onset:.0f} Angstrom is not used for the sensitivity function.'
        )
        gpm[wave > onset] = False
        wave[wave > onset] = 0.0

    def _second_order_advice(self, airmass, onset):
        """
        Warn the user about the limitations of the correction of the
        second-order light of a standard star.

        Parameters
        ----------
        airmass : :obj:`float`
            Airmass of the standard star
        onset : :obj:`float`
            Wavelength above which there is second-order light (Angstrom)
        """
        # The differential atmospheric refraction displaces the second-order
        # image of the star: 1.9 arcsec * tan(z), between 3650 and 7107
        # Angstrom, for the atmospheric pressure of the GTC
        displacement = 1.9 * np.sqrt(max(airmass**2 - 1.0, 0.0))
        if displacement > 1.5:
            log.warning(
                f'The airmass of the standard star is {airmass:.2f}.  Because of the atmospheric '
                f'refraction, its second-order image is up to {displacement:.1f} arcsec away from '
                'the star.  The correction for the second-order light assumes that the extraction '
                'aperture includes this image; otherwise, too much light is subtracted.'
            )
        if self.pypeline == 'MultiSlit':
            log.warning(
                'The second-order light has only been subtracted from the standard star.  PypeIt '
                'does not subtract it from the spectra of your targets, so the flux calibrated '
                f'spectra of blue targets will be too bright above {onset:.0f} Angstrom.'
            )


def _most_recent_per_group(indx, mjd, group):
    """
    Select the most recent frame of each group of frames.

    Args:
        indx (`numpy.ndarray`_):
            Indices of the frames to select from.
        mjd (`numpy.ndarray`_):
            MJD of the start of each frame (all frames, not only those
            selected by ``indx``).
        group (`numpy.ndarray`_):
            The group to which each frame belongs (all frames, not only those
            selected by ``indx``); e.g., the name of the arc lamp.

    Returns:
        `numpy.ndarray`_: Indices of the most recent frame of each group.
    """
    # Sort from the most to the least recent frame, so that the first frame of
    # each group is the most recent one
    srt = indx[np.argsort(mjd[indx], kind='stable')[::-1]]
    _, first = np.unique(group[srt], return_index=True)
    return srt[first]


class GTCMAATSpectrograph(GTCOSIRISPlusSpectrograph):
    pypeline = 'SlicerIFU'
    name = 'gtc_maat'
    supported = False

    def init_meta(self):
        super().init_meta()
        # The AIRMASS card is recorded at the start of the exposure; compute
        # the airmass at the midpoint instead (see compound_meta)
        self.meta['airmass'] = dict(card=None, compound=True)
        self.meta['obstime'] = dict(card=None, compound=True, required=False)
        self.meta['pressure'] = dict(card=None, compound=True, required=False)
        self.meta['temperature'] = dict(card=None, compound=True, required=False)
        self.meta['humidity'] = dict(card=None, compound=True, required=False)

    def compound_meta(self, headarr, meta_key):
        """
        Methods to generate metadata requiring interpretation of the header
        data, instead of simply reading the value of a header card.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects.
            meta_key (:obj:`str`):
                Metadata keyword to construct.

        Returns:
            object: Metadata value read from the header(s).
        """
        if meta_key == 'airmass':
            # Compute the airmass at the midpoint of the exposure, consistent
            # with the parallactic angle used for the DAR correction.  As for
            # the parallactic angle, the exposure starts at DATE-OBS.
            airmass = self.compute_airmass(headarr, obstime=Time(headarr[0]['DATE-OBS']))
            if np.isnan(airmass):
                # The pointing is below the horizon; e.g., for calibrations
                # taken with the telescope parked.  Use the header value.
                log.debug('Pointing is below the horizon; using the AIRMASS card.')
                return headarr[0]['AIRMASS']
            return airmass
        return super().compound_meta(headarr, meta_key)

    @classmethod
    def default_pypeit_par(cls):
        par = super().default_pypeit_par()

        # LACosmics parameters
        par['scienceframe']['process']['sigclip'] = 4.0
        par['scienceframe']['process']['objlim'] = 1.5
        par['scienceframe']['process']['use_illumflat'] = False  # illumflat is applied when building the relative scale image in reduce.py, so should be applied to scienceframe too.
        par['scienceframe']['process']['use_specillum'] = False  # apply relative spectral illumination
        par['scienceframe']['process']['spat_flexure_method'] = "skip"  # don't correct for spatial flexure - varying spatial illumination profile could throw this correction off. Also, there's no way to do astrometric correction if we can't correct for spatial flexure of the contbars frames
        par['scienceframe']['process']['use_biasimage'] = False
        par['scienceframe']['process']['use_darkimage'] = False
        # Science frames are identified by their observing mode, whatever
        # their exposure time; see check_frame_type
        par['scienceframe']['exprng'] = [None, None]

        # Perform some illumination corrections.
        par['calibrations']['flatfield']['slit_illum_finecorr'] = True
        par['calibrations']['flatfield']['slit_illum_relative'] = True  # Calculate the relative slit illumination
        par['calibrations']['flatfield']['slit_illum_ref_idx'] = 12  # The reference index - this should probably be the same for the science frame
        par['calibrations']['flatfield']['slit_illum_smooth_npix'] = 10  # Sufficiently small value so less structure in relative weights

        # Spatial flexure: measure the spatial flexure of each slit edge separately.
        par['calibrations']['pixelflatframe']['process']['spat_flexure_method'] = "edge"
        par['calibrations']['illumflatframe']['process']['spat_flexure_method'] = "edge"
        par['calibrations']['arcframe']['process']['spat_flexure_method'] = "edge"
        par['calibrations']['tiltframe']['process']['spat_flexure_method'] = "edge"

        # Don't do 1D extraction for 3D data - it's meaningless because the DAR correction must be performed on the 3D data.
        par['reduce']['extraction']['skip_extraction'] = True  # Because extraction occurs before the DAR correction, don't extract

        # Decrease the wave tilts order, given the shorter slits of the IFU
        par['calibrations']['tilts']['spat_order'] = 2
        par['calibrations']['tilts']['spec_order'] = 2
        par['calibrations']['wavelengths']['fwhm_spec_order'] = 2
        par['calibrations']['wavelengths']['fwhm_spat_order'] = 2
        # All slices cover a similar wavelength range, so calibrate a stack of
        # the arc spectra of all slices, and use it as the template for each
        # slice.  This is more robust when the arc lines are weak.
        par['calibrations']['wavelengths']['stack_slits'] = True

        # Tweak the slit edges using the gradient method for SlicerIFU
        par['calibrations']['slitedges']['pad'] = 0  # Do not pad the slits - this ensures that the tweak_edges method=gradient guarantees that the edges are defined at the maximum gradient.
        par['calibrations']['flatfield']['tweak_slits'] = False  # Tweak the slit edges
        par['calibrations']['flatfield']['tweak_method'] = 'gradient'  # The gradient method is better for SlicerIFU.
        par['calibrations']['flatfield']['tweak_slits_thresh'] = 0.0  # Make sure the full slit is used (i.e. when the illumination fraction is > 0.5)
        # par['calibrations']['flatfield']['tweak_slits_maxfrac'] = 0.0  # Make sure the full slit is used (i.e. no padding)
        par['calibrations']['flatfield']['tweak_slits_maxfrac'] = 0.1

        # Make sure that this is reduced as a slit (as opposed to fiber) spectrograph
        par['reduce']['cube']['slit_spec'] = True
        par['reduce']['cube']['combine'] = False  # Make separate spec3d files from the input spec2d files

        # Sky subtraction parameters
        par['reduce']['skysub']['no_poly'] = True
        par['reduce']['skysub']['bspline_spacing'] = 0.6
        par['reduce']['skysub']['joint_fit'] = False
        # par['reduce']['findobj']['skip_skysub'] = True
        # par['reduce']['findobj']['skip_final_global'] = True

        # Spatial flexure of the science frames.  Their slit edges are only
        # illuminated by the sky, and the edges of individual slits cannot be
        # refined reliably (sky lines and objects near the edges can shift the
        # refined edge by a pixel or more), so a single shift is measured for
        # the detector.  This is consistent to a few thousandths of a pixel
        # between consecutive exposures.  If fewer than 25% of the traced
        # slit-edge pixels are matched by an edge in the image (e.g. because
        # the frame is too faint), the cross-correlation is not reliable, and
        # no spatial flexure is applied.
        par['scienceframe']['process']['spat_flexure_method'] = "detector"
        par['scienceframe']['process']['spat_flexure_minfrac'] = 0.25

        # Don't correct flexure by default, but you should use slitcen,
        # because this is a slit-based IFU where no objects are extracted.
        par['flexure']['spec_method'] = 'skip'
        par['flexure']['spec_maxshift'] = 3  # Just in case someone switches on spectral flexure, this needs to be minimal

        # Flux calibration parameters
        par['sensfunc']['UVIS']['extinct_correct'] = False  # This must be False - the extinction correction is performed when making the datacube
        # Use the boxcar extraction for the sensitivity function: the optimal
        # extraction of a datacube misses the light in the wings of the standard
        par['sensfunc']['extr'] = 'BOX'

        return par

    def warnings_coadd_datacube(
        self, dispname, cube_range, data_range, voxel_size, sens_range=None, line_range=None,
        second_order_range=None
    ):
        """
        Check the datacubes made by ``pypeit_coadd_datacube``, and list
        anything that the user should be aware of.

        In addition to the checks of the parent class, this states whether the
        second-order light has been accounted for.  See
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.warnings_coadd_datacube`
        for the description of the arguments.

        Returns
        -------
        messages : :obj:`list`
            The warnings (:obj:`str`).  An empty list if there are none.
        """
        messages = super().warnings_coadd_datacube(
            dispname, cube_range, data_range, voxel_size, sens_range=sens_range,
            line_range=line_range, second_order_range=second_order_range
        )
        onset = self.second_order_onset(dispname)
        if onset is None or 'wave' not in cube_range:
            return messages
        wave_max = min(cube_range['wave'][1], data_range['wave'][1])
        if wave_max <= onset:
            return messages

        measured = self.second_order_ratio(dispname, onset)[0] is not None
        message = (
            f'Second-order light contaminates the {dispname} data above {onset:.0f} Angstrom.  '
        )

        # Does the sensitivity function cover the contaminated wavelengths?
        tol = 2 * voxel_size['wave']
        if sens_range is not None and max(rng[1] for rng in sens_range.values()) <= onset + tol:
            message += (
                'These wavelengths are masked, because the sensitivity function does not cover '
                'them.'
            )
            if measured:
                message += (
                    '  To calibrate them, remake the sensitivity function: pypeit_sensfunc now '
                    'corrects the standard star for second-order light, up to '
                    f'{self.standard_wave_limits(dispname)[1]:.0f} Angstrom.'
                )
            return messages + [message]

        # The targets
        if second_order_range is None:
            message += 'It has NOT been subtracted from the datacube'
            if measured:
                message += (
                    ', so the fluxes of blue targets are too high at these wavelengths (e.g., for '
                    'R300B at 7000-9200 Angstrom, by 2-16% for an F star and 12-60% for a hot '
                    'white dwarf).  To subtract it, set "subtract_second_order = True" in the '
                    '[reduce][[cube]] block of the coadd3d file (this is off by default).'
                )
            else:
                message += (
                    ', so the fluxes of blue targets are too high at these wavelengths.  PypeIt '
                    'has no correction for this grism.'
                )
        else:
            message += (
                'It has been subtracted from the datacube at '
                f'{second_order_range[0]:.0f}-{second_order_range[1]:.0f} Angstrom.'
            )
            if second_order_range[0] > onset + tol:
                message += (
                    f'  It has NOT been subtracted at {onset:.0f}-{second_order_range[0]:.0f} '
                    'Angstrom, because the light that arrives there in second order is not in the '
                    'data.'
                )

        # The standard star
        if sens_range is not None:
            message += (
                '  It has been accounted for in the sensitivity function (if this was made with '
                'PypeIt 3.1 or later).' if measured
                else '  It has NOT been accounted for in the sensitivity function.'
            )
        elif measured and second_order_range is None:
            message += '  If this is a standard star, pypeit_sensfunc will correct its spectrum.'
        return messages + [message]

    def check_frame_type(self, ftype, fitstbl, exprng=None):
        """
        Check for frames of the provided type.

        MAAT frames are identified by their observing mode (the ``OBSMODE``
        card, held by the ``idname`` metadata):

            - ``bias``: as for OSIRIS+ (``OBJECT`` is ``Bias``), whatever the
              mask, because biases are matched to the other frames by their
              binning.
            - ``arc``, ``tilt``: ``OsirisCalibrationLamp`` frames.
            - ``pixelflat``: ``OsirisSpectralFlat`` frames (internal lamp
              flats) with ``OBJECT`` set to ``SpectralFlat``.  Acquisition
              images are sometimes taken in this mode with the lamps off.
            - ``illumflat``: ``OsirisDomeFlat`` frames.
            - ``trace``: ``OsirisSkyFlat`` (twilight) and ``OsirisDomeFlat``
              frames.
            - ``science``: all other frames, including standard stars and
              dedicated sky frames, whatever their exposure time.

        All frames other than biases must have been taken through the MAAT
        mask (``MASKNAME``).  Frames taken in ``OsirisDark`` mode, which is
        also used for manual test exposures, are never typed, and ``standard``
        frames are never assigned.  :func:`vet_assigned_ftypes` then selects
        the calibration frames to use for each configuration.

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
        """
        if ftype == 'bias':
            return super().check_frame_type(ftype, fitstbl, exprng=exprng)
        good_exp = (
            framematch.check_frame_exptime(fitstbl['exptime'], exprng)
            & (fitstbl['decker'] == 'MAAT')
        )
        mode = fitstbl['idname']
        if ftype in ['arc', 'tilt']:
            return good_exp & (mode == 'OsirisCalibrationLamp')
        if ftype == 'pixelflat':
            is_flat = np.char.find(np.char.lower(fitstbl['target']), 'spectralflat') != -1
            return good_exp & (mode == 'OsirisSpectralFlat') & is_flat
        if ftype == 'illumflat':
            return good_exp & (mode == 'OsirisDomeFlat')
        if ftype == 'trace':
            return good_exp & np.isin(mode, ['OsirisSkyFlat', 'OsirisDomeFlat'])
        if ftype == 'science':
            calib_modes = [
                'OsirisBias', 'OsirisDark', 'OsirisCalibrationLamp', 'OsirisSpectralFlat',
                'OsirisDomeFlat', 'OsirisSkyFlat'
            ]
            return good_exp & np.logical_not(np.isin(mode, calib_modes))

        log.debug(f'Cannot determine if frames are of type {ftype}.')
        return np.zeros(len(fitstbl), dtype=bool)

    def vet_assigned_ftypes(self, type_bits, fitstbl):
        """
        Select the calibration frames to use for each MAAT configuration.

        NOTE: this function should only be called when running
        ``pypeit_setup``, in order to not overwrite any user-provided frame
        types.

        The frames typed by :func:`check_frame_type` are vetted separately for
        each instrument configuration (see :func:`configuration_keys`):

            - ``arc``, ``tilt``: one frame per arc-lamp composition (the
              ``OBJECT`` card; e.g. ``ArcLamp_Ne``), the most recent one,
              because a repeated arc is normally a retake.
            - ``pixelflat``, ``illumflat``: the frames with the same exposure
              time as the most recent frame of that type.  Frames with
              different exposure times are combined without scaling, and a
              sequence repeated with another exposure time is normally a
              retake (e.g. of saturated or faint frames) or follows a test
              sequence.
            - ``trace``: a single twilight flat, the one with the longest
              exposure time (the earliest of these, if there are several).  If
              there are no twilight flats, the ``illumflat`` frames are used.

        Args:
            type_bits (`numpy.ndarray`_):
                Array with the frame types assigned to each frame.  It is
                modified in place.
            fitstbl (:class:`~pypeit.metadata.PypeItMetaData`):
                The class holding the metadata for all the frames.

        Returns:
            `numpy.ndarray`_: The updated frame types.
        """
        type_bits = super().vet_assigned_ftypes(type_bits, fitstbl)
        bitmask = fitstbl.type_bitmask
        mjd = np.asarray(fitstbl['mjd'], dtype=float)
        exptime = np.asarray(fitstbl['exptime'], dtype=float)
        target = np.asarray(fitstbl['target']).astype(str)
        mode = np.asarray(fitstbl['idname']).astype(str)
        # The configurations are only assigned after the frames are typed, so
        # group the frames by the values of the configuration keys
        config = np.array([
            '|'.join(values) for values in
            zip(*[np.asarray(fitstbl[key]).astype(str) for key in self.configuration_keys()])
        ])
        is_arc = (
            bitmask.flagged(type_bits, flag='arc') | bitmask.flagged(type_bits, flag='tilt')
        )
        for setup in np.unique(config):
            in_setup = config == setup

            # Arcs: the most recent frame of each lamp composition
            arcs = np.where(in_setup & is_arc)[0]
            keep = _most_recent_per_group(arcs, mjd, target)
            drop = np.setdiff1d(arcs, keep)
            type_bits[drop] = bitmask.turn_off(type_bits[drop], flag=['arc', 'tilt'])

            # Flats: the frames with the exposure time of the most recent frame
            for ftype in ['pixelflat', 'illumflat']:
                flats = np.where(in_setup & bitmask.flagged(type_bits, flag=ftype))[0]
                if len(flats) == 0:
                    continue
                latest = flats[np.argmax(mjd[flats])]
                drop = flats[np.logical_not(np.isclose(exptime[flats], exptime[latest]))]
                type_bits[drop] = bitmask.turn_off(type_bits[drop], flag=ftype)

            # Trace: a single twilight flat, or the illumination flats
            traces = np.where(in_setup & bitmask.flagged(type_bits, flag='trace'))[0]
            sky = traces[mode[traces] == 'OsirisSkyFlat']
            if len(sky) > 0:
                longest = sky[exptime[sky] == np.max(exptime[sky])]
                keep = longest[[np.argmin(mjd[longest])]]
            else:
                keep = traces[bitmask.flagged(type_bits[traces], flag='illumflat')]
            drop = np.setdiff1d(traces, keep)
            type_bits[drop] = bitmask.turn_off(type_bits[drop], flag='trace')

        return type_bits

    def sky_position_angle(self, hdr):
        r"""
        Position angle of the MAAT field on the sky.

        This is the angle, from North through East, of the long axis of the
        slices (i.e., the direction of increasing spatial pixel).  The slice
        number increases toward this angle minus 90 degrees.

        The WCS that the telescope writes to the raw OSIRIS+ headers is not
        rotated when the instrument position angle (the ``IPA`` card) is
        127.215 degrees.  The slices are rotated by 1.87 +/- 0.35 degrees from
        this direction, so

        .. math::

            {\rm PA} = {\rm IPA} - 127.215^\circ + 1.87^\circ

        The rotation was measured with the dithers of a star, the images of
        SN2025wny, and a *Gaia* star near BD+28 4211, at several rotator
        angles.

        If the rotator is held at a fixed mechanical angle, instead of
        following a position angle on the sky, ``IPA`` is a copy of the
        rotator angle (the ``ROTANG`` card).  It is therefore compared to the
        instrument position angle given by the rotator and parallactic angles
        at the start of the exposure,

        .. math::

            {\rm IPA} = {\rm ROTANG} + q + 180^\circ,

        and the latter is used, with a warning, if they differ by more than
        1 degree.  In exposures that follow a position angle, the two agree to
        within 0.2 degrees.

        Parameters
        ----------
        hdr : :class:`astropy.io.fits.Header`
            The header of the raw frame.

        Returns
        -------
        posang : :obj:`float`
            The position angle in degrees, in the range :math:`[-180, 180)`.
            If the header has no ``IPA`` card (e.g., simulated data), the
            angle is set to 0, with a warning.
        """
        if 'IPA' not in hdr:
            log.warning('No IPA card in the header; assuming that North is along the slices.')
            return 0.
        ipa = hdr['IPA']
        if 'ROTANG' in hdr:
            ra, dec, obstime, _ = self._exposure_pointing([hdr], obstime=Time(hdr['DATE-OBS']))
            parangle = meta.parallactic_angle(
                ra, dec, obstime, self.telescope['longitude'], self.telescope['latitude'],
                self.telescope['elevation']
            )
            ipa_rot = hdr['ROTANG'] + np.degrees(parangle) + 180.
            if np.abs((ipa - ipa_rot + 180.) % 360. - 180.) > 1.:
                log.warning(
                    f'The instrument position angle in the header (IPA = {ipa:.2f} deg) is not '
                    'consistent with the rotator and parallactic angles, e.g., because the '
                    f'rotator was held at a fixed angle.  Using {ipa_rot % 360.:.2f} deg instead.'
                )
                ipa = ipa_rot
        return (ipa - 127.215 + 1.87 + 180.) % 360. - 180.

    def field_center(self, hdr, posang):
        """
        Sky coordinates of the center of the MAAT field.

        The RA and Dec in the headers are the pointing of the telescope, i.e.,
        the axis of the rotator.  In the frame of the instrument, the center
        of the field (the middle of the 12th slice) is offset from it by 102.8
        arcsec along the slices, toward the position angle of the field, and
        by 65.0 arcsec toward increasing slice number.

        The offset was measured with targets with known coordinates.  It is
        the same, to within about 1 arcsec, for all targets and rotator angles
        in December 2026, and in October 2026 and May 2026 to within the
        errors of the telescope pointing (up to about 5 arcsec).  The latter
        are not recorded in the headers, so they limit the accuracy of the
        coordinates.

        Parameters
        ----------
        hdr : :class:`astropy.io.fits.Header`
            The header of the raw frame.
        posang : :obj:`float`
            The position angle of the field in degrees; see
            :func:`sky_position_angle`.

        Returns
        -------
        center : :class:`astropy.coordinates.SkyCoord`
            The coordinates of the center of the field.  If the header has no
            ``IPA`` card (e.g., simulated data), this is the RA and Dec in the
            header.
        """
        pointing = SkyCoord(
            self.get_meta_value([hdr], 'ra'), self.get_meta_value([hdr], 'dec'),
            unit=(units.deg, units.deg)
        )
        if 'IPA' not in hdr:
            return pointing
        along, across = 102.8, 65.0
        return pointing.directional_offset_by(
            (posang - np.degrees(np.arctan2(across, along)))*units.deg,
            np.hypot(along, across)*units.arcsec
        )

    def get_wcs(self, hdr, slits, platescale, wave0, dwv, spatial_scale=None):
        """
        Construct/Read a World-Coordinate System for a frame.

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

        Returns:
            `astropy.wcs.WCS`_: The world-coordinate system.
        """
        log.info("Calculating the WCS")
        # Get the x and y binning factors, and the typical slit length
        _, binspat = parse.parse_binning(self.get_meta_value([hdr], 'binning'))

        # Get the pixel and slice scales
        pxscl = platescale * binspat / 3600.0  # Need to convert arcsec to degrees
        slscl = self.get_meta_value([hdr], 'slitwid')
        if spatial_scale is not None:
            if pxscl > spatial_scale / 3600.0:
                log.warning("Spatial scale requested ({0:f}'') is less than the pixel scale ({1:f}'')".format(spatial_scale, pxscl*3600.0))
            # Update the pixel scale
            pxscl = spatial_scale / 3600.0  # 3600 is to convert arcsec to degrees

        # Get the typical slit length (this changes by ~0.3% over all slits, so a constant is fine for now)
        # NOTE: The slit length does not include the spatial flexure of the frame,
        # so that the WCS reference pixel is the same for all frames reduced with
        # the same slits.  The spatial flexure is accounted for when calculating
        # the RA and Dec of each pixel (see SlitTraceSet.get_radec_image).
        slitlength = int(np.round(np.median(slits.get_slitlengths(median=True))))

        # Get the position angle (degrees) and the center of the field
        skypa = self.sky_position_angle(hdr)
        crota = np.radians(-skypa)
        coord = self.field_center(hdr, skypa)

        # Calculate the fits coordinates
        cdelt1 = -slscl
        cdelt2 = pxscl
        # Calculate the CD Matrix
        cd11 = cdelt1 * np.cos(crota)                          # RA degrees per column
        cd12 = abs(cdelt2) * np.sign(cdelt1) * np.sin(crota)   # RA degrees per row
        cd21 = -abs(cdelt1) * np.sign(cdelt2) * np.sin(crota)  # DEC degress per column
        cd22 = cdelt2 * np.cos(crota)                          # DEC degrees per row
        # Get reference pixels: the middle of the 12th of the 23 slices (slices
        # and pixels along the slices are counted from 1 in the WCS, but from 0
        # by SlitTraceSet.get_radec_image)
        crpix1 = 12.
        crpix2 = slitlength / 2. + 1.
        crpix3 = 1.

        # Create a new WCS object.
        log.info("Generating MAAT WCS")
        w = wcs.WCS(naxis=3)
        w.wcs.equinox = hdr['EQUINOX']
        w.wcs.name = 'MAAT'
        w.wcs.radesys = 'FK5'
        # Insert the coordinate frame
        w.wcs.cname = ['MAAT RA', 'MAAT DEC', 'MAAT Wavelength']
        w.wcs.cunit = [units.degree, units.degree, units.Angstrom]
        w.wcs.ctype = ["RA---TAN", "DEC--TAN", "WAVE"]
        w.wcs.crval = [coord.ra.deg, coord.dec.deg, wave0]  # RA, DEC, and wavelength zeropoints
        w.wcs.crpix = [crpix1, crpix2, crpix3]  # RA, DEC, and wavelength reference pixels
        w.wcs.cd = np.array([[cd11, cd12, 0.0], [cd21, cd22, 0.0], [0.0, 0.0, dwv]])
        w.wcs.lonpole = 180.0  # Native longitude of the Celestial pole
        w.wcs.latpole = 0.0  # Native latitude of the Celestial pole

        return w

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
            are :math:`(\lambda,y,x)`.
        """
        xbins = np.arange(1 + 23) - 0.5  # 23 is for 23 slices
        ybins = self.slice_pixel_bins(minmax)
        spec_bins = np.arange(1+num_wave) - 0.5
        return spec_bins, ybins, xbins


class GTCOSIRISSpectrograph(spectrograph.Spectrograph):
    """
    Child of Spectrograph to handle GTC/OSIRIS specific code (old detector: MAT-44-82)
    """
    ndet = 2
    name = 'gtc_osiris'
    telescope = telescopes.GTCTelescopePar()
    camera = 'OSIRIS'
    url = 'http://www.gtc.iac.es/instruments/osiris/'
    header_name = 'OSIRIS'
    supported = True
    comment = 'See :doc:`gtc_osiris`'

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

        Detector data from `here
        <http://www.gtc.iac.es/instruments/osiris/>`__.

        Args:
            det (:obj:`int`):
                1-indexed detector number.
            hdu (`astropy.io.fits.HDUList`_, optional):
                The open fits file with the raw image of interest.  If not
                provided, frame-dependent parameters are set to a default.

        Returns:
            :class:`~pypeit.images.detector_container.DetectorContainer`:
            Object with the detector metadata.
        """
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')
        #detwin2 = '[1:4102,300:600]' if self.par['rdx']['quicklook'] else '[1:4102,52:1920]'

        # Detector 1
        detector_dict1 = dict(
            binning         = binning,
            det             = 1,
            dataext         = 1,  # Not sure this is used
            specaxis        = 0,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.127,  # arcsec per pixel
            darkcurr        = 0.0,  # e-/pixel/hour
            saturation      = 65535., # ADU
            nonlinear       = 0.95,
            mincounts       = -1e10,
            numamplifiers   = 1,
            gain            = np.atleast_1d([0.95]),
            ronoise         = np.atleast_1d([4.5]),
            datasec         = np.atleast_1d('[1:4102,280:2048]'),
            oscansec        = np.atleast_1d('[1:4102,6:44]')
            )
        # Detector 2
        detector_dict2 = dict(
            binning         = binning,
            det             = 2,
            dataext         = 2,  # Not sure this is used
            specaxis        = 0,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.127,
            darkcurr        = 0.0,  # e-/pixel/hour
            saturation      = 65535., # ADU
            nonlinear       = 0.95,
            mincounts       = -1e10,
            numamplifiers   = 1,
            gain            = np.atleast_1d([0.95]),
            ronoise         = np.atleast_1d([4.5]),
            datasec         = np.atleast_1d('[1:4102,52:1920]'),
            oscansec        = np.atleast_1d('[1:4102,6:40]')
            )

        detectors = [detector_dict1, detector_dict2]
        # Return
        return detector_container.DetectorContainer(**detectors[det-1])


    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        # Ignore PCA
        par['calibrations']['slitedges']['sync_predict'] = 'nearest'
        par['calibrations']['slitedges']['bound_detector'] = True

        # Set pixel flat combination method
        par['calibrations']['pixelflatframe']['process']['combine'] = 'median'
        # Wavelength calibration methods
        par['calibrations']['wavelengths']['method'] = 'full_template'
        par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI','ArI']
        par['calibrations']['wavelengths']['reid_cont_sub'] = False

        # Set the default exposure time ranges for the frame typing
        par['scienceframe']['exprng'] = [90, None]
        par['calibrations']['biasframe']['exprng'] = [None, 0.001]
        par['calibrations']['darkframe']['exprng'] = [999999, None]     # No dark frames
        par['calibrations']['pinholeframe']['exprng'] = [999999, None]  # No pinhole frames
        par['calibrations']['arcframe']['exprng'] = [None, None]  # Long arc exposures
        par['calibrations']['arcframe']['process']['clip'] = False
        par['calibrations']['standardframe']['exprng'] = [None, 180]
        # Multiple arcs with different lamps, so can't median combine nor clip, also need to remove continuum
        par['calibrations']['arcframe']['process']['combine'] = 'mean'
        par['calibrations']['arcframe']['process']['subtract_continuum'] = True
        par['calibrations']['tiltframe']['process']['clip'] = False
        par['calibrations']['tiltframe']['process']['combine'] = 'mean'
        par['calibrations']['tiltframe']['process']['subtract_continuum'] = True

        # Increase the wave tilts order, given the longish slit
        par['calibrations']['tilts']['spat_order'] = 5
        par['calibrations']['tilts']['spec_order'] = 5

        #Only extract one object per standard frame
        par['reduce']['findobj']['maxnumber_std']=1

        # Turn off the 2D fit - this seems to be giving bad results for OSIRIS
        par['reduce']['skysub']['no_poly'] = True

        # Don't extrapolate the sensitivity function for the low resolution gratings
        # Sensitivity function parameters
        par['sensfunc']['extrap_blu'] = 0.0
        par['sensfunc']['extrap_red'] = 0.0
        par['fluxcalib']['extrap_sens'] = True
        par['sensfunc']['algorithm'] = 'IR'
        par['sensfunc']['polyorder'] = 13
        par['sensfunc']['IR']['maxiter'] = 2
        par['sensfunc']['IR']['telgridfile'] = 'TellPCA_3000_26000_R10000.fits'
        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        self.meta = {}
        # Required (core)
        self.meta['ra'] = dict(ext=0, card='RA')
        self.meta['dec'] = dict(ext=0, card='DEC')
        self.meta['target'] = dict(ext=0, card='object')
        self.meta['idname'] = dict(ext=0, card='obsmode')
        self.meta['decker'] = dict(ext=0, card='MASKNAME')
        self.meta['binning'] = dict(card=None, compound=True)  # Uses CCDSUM
        self.meta['detector']=dict(ext=0,card='detector')
        self.meta['mjd'] = dict(ext=0, card='MJD-OBS')
        self.meta['exptime'] = dict(ext=0, card='EXPTIME')
        self.meta['airmass'] = dict(ext=0, card='AIRMASS')
        self.meta['dispname'] = dict(ext=0, card='GRISM')
        self.meta['datasec'] = dict(ext=1, card='DATASEC')
        self.meta['dichroic'] = dict(ext=0, card='FILTER1')
        self.meta['instrument'] = dict(ext=0, card='INSTRUME')

    def compound_meta(self, headarr, meta_key):
        """
        Methods to generate metadata requiring interpretation of the header
        data, instead of simply reading the value of a header card.

        Args:
            headarr (:obj:`list`):
                List of `astropy.io.fits.Header`_ objects.
            meta_key (:obj:`str`):
                Metadata keyword to construct.

        Returns:
            object: Metadata value read from the header(s).
        """
        if meta_key == 'binning':
            binspatial, binspec = parse.parse_binning(headarr[0]['CCDSUM'])
            binning = parse.binning2string(binspec, binspatial)
            return binning
        elif meta_key == 'obstime':
            return Time(headarr[0]['DATE-END'])

    def configuration_keys(self):
        """
        Return the metadata keys that define a unique instrument
        configuration.

        This list is used by :class:`~pypeit.metadata.PypeItMetaData` to
        identify the unique configurations among the list of frames read
        for a given reduction.

        Returns:
            :obj:`list`: List of keywords of data pulled from file headers
            and used to constuct the :class:`~pypeit.metadata.PypeItMetaData`
            object.
        """
        return ['dispname', 'decker', 'binning']

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        Returns:
            :obj:`list` : The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        return super().pypeit_file_keys() + ['idname']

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
        return ['GRISM', 'MASKNAME', 'CCDSUM', 'obsmode']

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
        """
        good_exp = framematch.check_frame_exptime(fitstbl['exptime'], exprng)
        if ftype in ['science','standard']:
            return good_exp & (fitstbl['target'] != 'ArcLamp_Xe') \
            & (fitstbl['target'] != 'ArcLamp_HgAr') \
            & (fitstbl['target'] != 'ArcLamp_Ne') \
            & (fitstbl['target'] != 'SpectralFlat') \
                    & (fitstbl['target'] != 'BIAS')
        if ftype in ['arc', 'tilt']:
            return good_exp & ((fitstbl['target'] == 'ArcLamp_Xe') \
            | (fitstbl['target'] == 'ArcLamp_HgAr') \
            | (fitstbl['target'] == 'ArcLamp_Ne'))
        if ftype in ['pixelflat', 'trace', 'illumflat']:
            return good_exp & (fitstbl['target'] == 'SpectralFlat')
        if ftype == 'bias':
            return good_exp & (fitstbl['target'] == 'BIAS')

        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)

    def config_independent_frames(self):
        """
        Define frame types that are independent of the fully defined
        instrument configuration.

        Bias and dark frames are considered independent of a configuration.
        Standards are assigned to the correct configuration frame group by
        grism (i.e. ignoring that they are taken with a wider slit).
        See :func:`~pypeit.metadata.PypeItMetaData.set_configurations`.

        Returns:
            :obj:`dict`: Dictionary where the keys are the frame types that
            are configuration independent and the values are the metadata
            keywords that can be used to assign the frames to a configuration
            group.
        """
        return {'standard': 'dispname','bias': 'binning', 'dark': 'binning'}

    def config_specific_par(
            self,
            inp:str|list|Path|fits.Header|Table,
            inp_par:parset.ParSet|None=None
        ) -> parset.ParSet:
        """
        Modify the PypeIt parameters to hard-wired values used for
        specific instrument configurations.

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
        # Start with instrument-wide parameters
        par = super().config_specific_par(inp, inp_par=inp_par)

        # Adjust parameters based on grating and idname
        grating = self.get_meta_value(inp, 'dispname')
        idname = self.get_meta_value(inp, 'idname')

        if idname == 'OsirisMOS':
            par['reduce']['findobj']['find_trim_edge'] = [1,1]
            par['calibrations']['slitedges']['sync_predict'] = 'pca'
            par['calibrations']['slitedges']['det_buffer'] = 1
        elif idname == 'OsirisLongSlitSpectroscopy':
            # Do not tweak the slit edges for longslit
            par['calibrations']['flatfield']['tweak_slits'] = False

        # Wavelength calibrations
        match grating:
            case 'R300B':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R300B.fits'
                par['reduce']['findobj']['find_min_max']=[750,2051]
            case 'R300R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R300R.fits'
                par['reduce']['findobj']['find_min_max']=[750,2051]
            case 'R500B':
                par['calibrations']['wavelengths']['lamps'] = ['HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R500B.fits'
                par['reduce']['findobj']['find_min_max']=[500,2051]
            case 'R500R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R500R.fits'
                par['reduce']['findobj']['find_min_max']=[450,2051]
            case 'R1000B':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R1000B.fits'
            case 'R1000R':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R1000R.fits'
            case 'R2000B':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2000B.fits'
            case 'R2500U':
                par['calibrations']['wavelengths']['lamps'] = ['XeI','HgI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500U.fits'
                par['calibrations']['wavelengths']['nsippet'] = 1
            case 'R2500V':
                par['calibrations']['wavelengths']['lamps'] = ['HgI','NeI','XeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500V.fits'
            case 'R2500R':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500R.fits'
            case 'R2500I':
                par['calibrations']['wavelengths']['lamps'] = ['ArI','XeI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'gtc_osiris_R2500I.fits'
                par['sensfunc']['algorithm'] = 'IR'
                par['sensfunc']['IR']['telgridfile'] = "TellPCA_3000_26000_R10000.fits"
            case _:
                log.warning('gtc_osiris.py: template arc missing for this grism! Trying holy-grail...')
                par['calibrations']['wavelengths']['method'] = 'holy-grail'

        # Return
        return par

    def bpm(self, filename, det, shape=None, msbias=None):
        """
        Generate a default bad-pixel mask.

        Even though they are both optional, either the precise shape for
        the image (``shape``) or an example file that can be read to get
        the shape (``filename`` using :func:`get_image_shape`) *must* be
        provided.

        Args:
            filename (:obj:`str` or None):
                An example file to use to get the image shape.
            det (:obj:`int`):
                1-indexed detector number to use when getting the image
                shape from the example file.
            shape (tuple, optional):
                Processed image shape
                Required if filename is None
                Ignored if filename is not None
            msbias (`numpy.ndarray`_, optional):
                Processed bias frame used to identify bad pixels. **This is
                ignored for KCWI.**

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  All values are set to
            0.
        """
        # Call the base-class method to generate the empty bpm; msbias is always set to None.
        bpm_img = super().bpm(filename, det, shape=shape, msbias=None)

        # Extract some header info
        head0 = fits.getheader(filename, ext=0)
        binning = head0['CCDSUM']

        # Construct a list of the bad columns
        bc = []
        if det == 1:
            # No bad pixel columns on detector 1
            pass
        elif det == 2:
            if binning == '1 1':
                # The BPM is based on 2x2 binning data, so the 2x2 numbers are just multiplied by two
                log.warning("BPM is likely over-estimated for 1x1 binning")
                bc = [[220, 222, 3892, 4100],
                      [952, 954, 2304, 4100]]
            elif binning == '2 2':
                bc = [[110, 111, 1946, 2050],
                      [476, 477, 1154, 2050]]
        else:
            log.warning("Bad pixel mask is not available for det={0:d} binning={1:s}".format(det, binning))
            bc = []

        # Apply these bad columns to the mask
        for bb in range(len(bc)):
            bpm_img[bc[bb][2]:bc[bb][3] + 1, bc[bb][0]:bc[bb][1] + 1] = 1

        return bpm_img

    def tweak_standard(self, wave_in, counts_in, counts_ivar_in, gpm_in, meta_table, trim_std_pixs=None,
                       log10_blaze_function=None, debug=False):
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
            Table containing meta data that is slupred from the :class:`~pypeit.specobjs.SpecObjs`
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
        # If trim_std_pixs is provided, use the base class method to trim the standard star
        if trim_std_pixs is not None:
            return super().tweak_standard(wave_in, counts_in, counts_ivar_in, gpm_in, meta_table,
                                          trim_std_pixs=trim_std_pixs, log10_blaze_function=log10_blaze_function)

        # Could check the wavelenghts here to do something more robust to header/meta data issues
        if 'R300R' in meta_table['DISPNAME']:
            wave_blue = 4800.0  # blue wavelength below which there is contamination
            wave_red = 9300.0  # red wavelength above which the spectrum is contaminated
        elif 'R500R' in meta_table['DISPNAME']:
            wave_blue = 4800.0  # blue wavelength below which there is contamination
            wave_red = 9300.0  # red wavelength above which the spectrum is contaminated
        elif 'R300B' in meta_table['DISPNAME']:
            wave_blue = 3400.0  # blue wavelength below which there is contamination
            wave_red = 6500.0  # red wavelength above which the spectrum is contaminated
        elif 'R500B' in meta_table['DISPNAME']:
            wave_blue = 3400.0  # blue wavelength below which there is contamination
            wave_red = 6500.0  # red wavelength above which the spectrum is contaminated
        elif 'R1000B' in meta_table['DISPNAME']:
            wave_blue = 3500.0  # blue wavelength below which there is contamination
            wave_red = 6300.0  # red wavelength above which the spectrum is contaminated
        else:
            # keep everything the same
            wave_blue = 0.0
            wave_red = np.inf

        second_order_region = (wave_in < wave_blue) | (wave_in > wave_red)
        wave = wave_in.copy()
        counts = counts_in.copy()
        counts_ivar = counts_ivar_in.copy()
        gpm = gpm_in.copy()

        wave[second_order_region] = 0.0
        counts[second_order_region] = 0.0
        counts_ivar[second_order_region] = 0.0
        # By setting the wavelengths to zero, we guarantee that the sensitvity function will only be computed
        # over the valid wavelength region. While we could mask, this would still produce a wave_min and wave_max
        # for the zeropoint that includes the bad regions, and the polynomial fits will extrapolate crazily there
        gpm[second_order_region] = False

        if log10_blaze_function is not None:
            log10_blaze_function_out = log10_blaze_function.copy()
            log10_blaze_function_out[second_order_region] = 0.0
        else:
            log10_blaze_function_out = None

        if debug:
           from matplotlib import pyplot as plt
           from pypeit import utils
           counts_sigma = np.sqrt(utils.inverse(counts_ivar_in))
           plt.plot(wave_in, counts, color='red', alpha=0.7, label='apodized flux')
           plt.plot(wave_in, counts_in, color='black', alpha=0.7, label='flux')
           plt.plot(wave_in, counts_sigma, color='blue', alpha=0.7, label='flux')
           plt.axvline(wave_blue, color='blue')
           plt.axvline(wave_red, color='red')
           plt.legend()
           plt.show()

        return wave, counts, counts_ivar, gpm, log10_blaze_function_out
