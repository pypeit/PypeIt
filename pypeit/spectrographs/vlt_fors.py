"""
Module for VLT FORS (1 and 2)

.. include:: ../include/links.rst
"""
from pathlib import Path
import re

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy import units

from pypeit import log
from pypeit import PypeItError
from pypeit import telescopes
from pypeit.core import parse
from pypeit.core import framematch
from pypeit.core import meta
from pypeit.spectrographs import spectrograph
from pypeit.spectrographs.slitmask import SlitMask
from pypeit.images import detector_container
from pypeit.par import parset

from IPython import embed

class VLTFORSSpectrograph(spectrograph.Spectrograph):
    """
    Child of Spectrograph to handle VLT/FORS specific code
    Parent for FORS1 and FORS2
    """
    ndet = 1  # Because each detector is written to a separate FITS file
    telescope = telescopes.VLTTelescopePar()
    url = 'https://www.eso.org/sci/facilities/paranal/instruments/fors.html'

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.
        
        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        # Always correct for flexure, starting with default parameters
        par['flexure']['spec_method'] = 'boxcar'

        # Median overscan
        #   IF YOU CHANGE THIS, YOU WILL NEED TO DEAL WITH THE OVERSCAN GOING ALONG ROWS
        for key in par['calibrations'].keys():
            if 'frame' in key:
                par['calibrations'][key]['process']['overscan_method'] = 'median'

        # Adjustments to slit and tilts for NIR
        par['calibrations']['slitedges']['edge_thresh'] = 50.
        par['calibrations']['slitedges']['fit_order'] = 3
        par['calibrations']['slitedges']['max_shift_adj'] = 0.5

        # Tilt parameters
        par['calibrations']['tilts']['tracethresh'] = 25.0
        par['calibrations']['tilts']['spat_order'] = 3
        par['calibrations']['tilts']['spec_order'] = 4

        # 1D wavelength solution
        par['calibrations']['wavelengths']['lamps'] = ['HeI', 'ArI']  # Grating dependent
        par['calibrations']['wavelengths']['rms_thresh_frac_fwhm'] = 0.07
        par['calibrations']['wavelengths']['sigdetect'] = 10.0
        par['calibrations']['wavelengths']['fwhm'] = 4.0  # Good for 2x binning
        par['calibrations']['wavelengths']['n_final'] = 4

        # Flats
        par['calibrations']['flatfield']['tweak_slits_thresh'] = 0.90
        par['calibrations']['flatfield']['tweak_slits_maxfrac'] = 0.10

        # Sensitivity function parameters
        par['sensfunc']['algorithm'] = 'IR'
        par['sensfunc']['polyorder'] = 5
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
        self.meta['ra'] = dict(ext=0, card='RA', required_ftypes=['science', 'standard'])  # Need to convert to : separated
        self.meta['dec'] = dict(ext=0, card='DEC', required_ftypes=['science', 'standard'])
        self.meta['target'] = dict(ext=0, card='OBJECT')
        self.meta['binning'] = dict(card=None, compound=True)

        self.meta['mjd'] = dict(ext=0, card='MJD-OBS')
        self.meta['exptime'] = dict(ext=0, card='EXPTIME')
        self.meta['airmass'] = dict(ext=0, card='HIERARCH ESO TEL AIRM START', required_ftypes=['science', 'standard'])
        #
        self.meta['decker'] = dict(card=None, compound=True, required_ftypes=['science', 'standard'])
        # Extras for config and frametyping
        self.meta['dispname'] = dict(ext=0, card='HIERARCH ESO INS GRIS1 NAME', required_ftypes=['science', 'standard'])
        self.meta['dispangle'] = dict(ext=0, card='HIERARCH ESO INS GRIS1 WLEN', rtol=2.0, required_ftypes=['science', 'standard'])
        self.meta['idname'] = dict(ext=0, card='HIERARCH ESO DPR CATG')
        self.meta['detector'] = dict(ext=0, card='EXTNAME')
        self.meta['instrument'] = dict(ext=0, card='INSTRUME')
        # Observing mode: LSS, MOS, MXU, IMG, ...
        self.meta['mode'] = dict(ext=0, card='HIERARCH ESO INS MODE')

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
            binspatial = headarr[0]['HIERARCH ESO DET WIN1 BINX']
            binspec = headarr[0]['HIERARCH ESO DET WIN1 BINY']
            binning = parse.binning2string(binspec, binspatial)
            return binning
        elif meta_key == 'decker':
            if 'DECKER' in headarr[0]:
                return headarr[0]['DECKER']
            mode = headarr[0]['HIERARCH ESO INS MODE']
            if mode in ['LSS', 'MOS']:
                # In order of precedence: the slit name (science frames), the
                # sequence target (e.g., standards observed with the MOS
                # slitlets), and the MOS configuration checksum.
                for card in [
                    'HIERARCH ESO INS SLIT NAME', 'HIERARCH ESO SEQ SPEC TARG',
                    'HIERARCH ESO INS MOS CHECKSUM'
                ]:
                    if card in headarr[0]:
                        return headarr[0][card]
                # Raise a KeyError so that get_meta_value handles a missing
                # decker the same way it handles any other missing header card.
                raise KeyError(f'No VLT/FORS2 {mode} decker card found in the header.')
            if mode == 'MXU':
                # The unique ID of the laser-cut mask
                return headarr[0]['HIERARCH ESO INS MASK ID']
            if mode == 'IMG':
                # This is for the bias frames
                return None
            raise PypeItError(
                f"PypeIt does not currently support VLT/FORS2 '{mode}' data reduction."
            )
        else:
            raise PypeItError("Not ready for this compound meta")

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
        return []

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
        # TODO: Allow for 'sky' frame type, for now include sky in
        # 'science' category
        if ftype == 'science':
            return good_exp & ((fitstbl['idname'] == 'SCIENCE')
                                | (fitstbl['target'] == 'STD,TELLURIC')
                                | (fitstbl['target'] == 'STD,SKY'))
        if ftype == 'standard':
            return good_exp & ((fitstbl['target'] == 'STD,FLUX')
                               | (fitstbl['target'] == 'STD'))
        if ftype == 'bias':
            return good_exp & (fitstbl['target'] == 'BIAS')
        if ftype == 'dark':
            return good_exp & (fitstbl['target'] == 'DARK')
        if ftype in ['pixelflat', 'trace', 'illumflat']:
            # Flats and trace frames are typed together
            return good_exp & ((fitstbl['target'] == 'LAMP,DFLAT')
                               | (fitstbl['target'] == 'LAMP,QFLAT')
                               | (fitstbl['target'] == 'FLAT,LAMP')
                               | (fitstbl['target'] == 'LAMP,FLAT'))
        if ftype == 'pinhole':
            # Don't type pinhole
            return np.zeros(len(fitstbl), dtype=bool)
        if ftype in ['arc', 'tilt']:
            return good_exp & ((fitstbl['target'] == 'LAMP,WAVE')
                               | (fitstbl['target'] == 'WAVE,LAMP'))

        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)


class VLTFORS2Spectrograph(VLTFORSSpectrograph):
    """
    Child to handle VLT/FORS2 specific code
    """

    name = 'vlt_fors2'
    camera = 'FORS2'
    header_name = 'FORS2'
    supported = True
    comment = '300I, 300V gratings. Supports LSS, MOS, and MXU modes.'
    focal_plane_scale = 528.
    """
    Scale of the VLT Cassegrain focal plane, where the MXU masks sit, in
    micron per arcsec (FORS2 User Manual, Section 2.3.1).
    """

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

        Args:
            det (:obj:`int`):
                1-indexed detector number.  ESO writes each of the two detectors
                to separate files.  When ``hdu`` is provided, this is ignored
                and instead the chip is determined by the header parameter
                "EXTNAME".  If ``hdu`` is None (for automatically generated
                documentation only), this can be used to set the chip (1 or 2)
                that is returned.
            hdu (`astropy.io.fits.HDUList`_, optional):
                The open fits file with the raw image of interest.  If not
                provided, frame-dependent parameters are set to a default.

        Returns:
            :class:`~pypeit.images.detector_container.DetectorContainer`:
            Object with the detector metadata.
        """
        if hdu is None:
            binning = '1,1'
            chip = 'CHIP1' if det == 1 else 'CHIP2'
        else:
            # Binning
            # TODO: Could this be detector dependent??
            binning = self.get_meta_value(self.get_headarr(hdu), 'binning')
            chip = self.get_meta_value(self.get_headarr(hdu), 'detector')

        # These numbers are from the ESO FORS2 user manual at: 0
        # http://www.eso.org/sci/facilities/paranal/instruments/fors/doc/VLT-MAN-ESO-13100-1543_P01.1.pdf
        # They are for the MIT CCD (which is the default detector) for the high-gain, 100 khZ readout mode used for
        # spectroscopy. The other readout modes are not yet implemented. The E2V detector is not yet supported!!

        # CHIP1
        detector_dict1 = dict(
            binning         = binning,
            det             = 1,
            dataext         = 0,
            specaxis        = 1,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.126,  # average between order 11 & 30, see manual
            darkcurr        = 2.1,  # e-/pixel/hour
            saturation      = 2.0e5,  # I think saturation may never be a problem here since there are many DITs
            nonlinear       = 0.80,
            mincounts       = -1e10,
            numamplifiers   = 1,
            gain            = np.atleast_1d(0.70),
            ronoise         = np.atleast_1d(2.9), # High gain
            datasec         = np.atleast_1d('[11:2059,:]'),  # For 1x binning, I think
            #oscansec=np.atleast_1d('[2062:,:]'),
            oscansec=np.atleast_1d('[1:10,:]'), # Overscan has artifacts so use pre-scan
        )
        # CHIP2
        detector_dict2 = dict(
            binning         = binning,
            det             = 1,  # ESO writes these to separate FITS images!!
            dataext         = 0,
            specaxis        = 1,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.126,  # average between order 11 & 30, see manual
            darkcurr        = 1.4,  # e-/pixel/hour
            saturation      = 2.0e5,  # I think saturation may never be a problem here since there are many DITs
            nonlinear       = 0.80,
            mincounts       = -1e10,
            numamplifiers   = 1,
            gain            = np.atleast_1d(0.70),
            ronoise         = np.atleast_1d(3.15),  # High gain
            datasec=np.atleast_1d('[11:2059,:]'),
            oscansec=np.atleast_1d('[2062:,:]'), # Pre-scan has artifacts, so use overscan
            #datasec=np.atleast_1d('[20:,0:2048]'),
            #oscansec=np.atleast_1d('[4:20,4:2044]'),
        )
        # Finish
        if chip == 'CHIP1':
            return detector_container.DetectorContainer(**detector_dict1)
        elif chip == 'CHIP2':
            return detector_container.DetectorContainer(**detector_dict2)
        else:
            raise PypeItError(f'Unknown chip: {chip}!')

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

        # Adjust parameters based on grating & decker used
        grating = self.get_meta_value(inp, 'dispname')
        decker = self.get_meta_value(inp, 'decker')

        # TODO: Should we allow the user to override these?

        #detector = self.get_meta_value(scifile, 'detector')
        #self.set_detector(detector)
        # Wavelengths
        #par['calibrations']['wavelengths']['nonlinear_counts'] = self.detector[0]['nonlinear'] * self.detector[0]['saturation']
        match grating:
            case 'GRIS_300I':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'vlt_fors2_300I.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case 'GRIS_300V':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'vlt_fors2_300V.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case 'GRIS_600z':
                par['calibrations']['wavelengths']['lamps'] = ['OH_NIRES']
                par['calibrations']['wavelengths']['method'] = 'holy-grail'
                # Since we are using the sky to fit the wavelengths don't correct for flexure
                par['flexure']['spec_method'] = 'skip'
                #par['reduce']['skysub']['bspline_spacing'] = 0.6
            case 'GRIS_1200B':
                par['calibrations']['wavelengths']['lamps'] = ['HeI', 'ArI','HgI','CdI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'vlt_fors2_1200B.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case 'GRIS_1200R':
                par['calibrations']['wavelengths']['lamps'] = ['HeI', 'HgI','NeI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'vlt_fors2_1200R.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case 'GRIS_1400V':
                par['calibrations']['wavelengths']['lamps'] = ['HeI','NeI','ArI','HgI','CdI']
                par['calibrations']['wavelengths']['reid_arxiv'] = 'vlt_fors2_1400V.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'

        # Observing mode.  PypeIt output files (e.g., spec1d files passed by
        # pypeit_sensfunc) written before ``mode`` was added to the metadata
        # do not include it.  The mode-specific parameters below only affect
        # the calibrations, so they are not needed in that case.
        try:
            mode = self.get_meta_value(inp, 'mode')
        except KeyError:
            mode = None

        # Long-slit observations: LSS mode, or MOS slitlets aligned to emulate
        # a long slit (used, e.g., for standard stars), whose decker names
        # follow the long-slit naming (``lSlit*`` or ``LSS*``).
        if mode == 'LSS' or (
            mode == 'MOS' and decker is not None and ('lSlit' in decker or 'LSS' in decker)
        ):
            par['calibrations']['slitedges']['sync_predict'] = 'nearest'

        # MXU: match the traced slits to the slit-mask design in the header,
        # and assign the design object names and coordinates to the detected
        # objects.  The design does not record where the targets sit within the
        # slits, so undetected objects are not force-extracted.
        if mode == 'MXU':
            par['calibrations']['slitedges']['use_maskdesign'] = True
            par['reduce']['slitmask']['assign_obj'] = True

        return par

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
        return {'bias': 'detector', 'dark': 'detector'}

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
        return ['dispname', 'dispangle', 'decker', 'detector']

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        The observing ``mode`` is added to the default keys so that it is
        listed in the :ref:`pypeit_file` and propagated to the headers of the
        output files, where :func:`config_specific_par` can read it.

        Returns:
            :obj:`list`: The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        return super().pypeit_file_keys() + ['mode']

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
        return ['HIERARCH ESO INS GRIS1 NAME', 'HIERARCH ESO INS GRIS1 WLEN',
                'HIERARCH ESO INS SLIT NAME', 'HIERARCH ESO SEQ SPEC TARG']

    def get_slitmask(self, filename, det=1):
        r"""
        Parse the MXU slit-mask design from a raw file header into
        :attr:`slitmask`.

        The design of an MXU mask is recorded in the primary header of every
        raw frame taken with it, as one set of ``HIERARCH ESO INS MOSn`` cards
        per aperture ``n`` (``RA``, ``DEC``, ``XPOS``, ``YPOS``, ``LEN``,
        ``WID``, ``WIDTH``, ``POSANG``, ``SHAPE``), along with the target name
        in ``HIERARCH ESO INS TARGn NAME``.  These cards are interpreted as
        follows:

            - ``RA``/``DEC`` are the sky coordinates of the slit center.  The
              header does not record where the target sits within the slit,
              so the expected object position is taken to be the slit center.
            - ``XPOS``/``YPOS`` are the slit center in the focal plane, in mm.
              ``XPOS`` runs along the dispersion direction and ``YPOS`` along
              the spatial direction; increasing ``YPOS`` corresponds to
              decreasing spatial pixel in the PypeIt frame.
            - ``LEN`` and ``WID`` are the slit length and width in arcsec,
              ``WIDTH`` is the slit width in mm, and ``POSANG`` is the tilt of
              the slit in degrees.

        An aperture is an alignment (reference) slit if its target name is
        ``refslit``; if the target-name card is absent, apertures with
        ``LEN`` :math:`\leq 1` arcsec are taken to be alignment slits.  All
        other apertures are science slits.  Only rectangular (``STRAIGHT``)
        slits are included; apertures of any other shape are skipped with a
        warning.

        The :class:`~pypeit.spectrographs.slitmask.SlitMask` is built as
        follows:

            - The slit IDs are the aperture numbers ``n``.
            - The ``corners`` are given in the focal plane, in mm, with
              :math:`x = -{\rm YPOS}` (increasing with spatial pixel) and
              :math:`y = {\rm XPOS}`.  The slit extends
              :math:`\pm {\rm LEN} \cos({\rm POSANG}) / 2` along :math:`x`
              (converted to mm with :attr:`focal_plane_scale`) and
              :math:`\pm {\rm WIDTH} / 2` along :math:`y`.
            - There is one object per science slit, at the slit center (top
              and bottom distances of :math:`{\rm LEN}/2`), named
              ``<mask ID>_<n>_<target name>`` (``<mask ID>_<n>`` if the target
              name is not available).  No magnitudes are available, so they
              are set to 0 with band ``'None'``.
            - The sky position angle of increasing spatial pixel,
              ``posx_pa``, is derived by fitting the slit ``RA``/``DEC`` as a
              rotation and scale of ``XPOS``/``YPOS``.  The header keyword
              ``INS MASK POSANG`` cannot be used for this because it is null
              (9999) in daytime calibration frames; where it is available,
              ``posx_pa`` should equal ``INS MASK POSANG`` :math:`-
              90^\circ`, and a warning is issued if it does not.  The
              position angle of each slit is ``posx_pa`` plus the slit
              ``POSANG``; the sign of the latter has not been verified
              against data with tilted slits.
            - ``mask_radec`` is the mean of the slit coordinates; the
              telescope pointing is not used because it is not recorded in
              the calibration frames.

        Parameters
        ----------
        filename : :obj:`str`, `Path`_
            Name of the raw file to read.
        det : :obj:`int`, optional
            1-indexed detector number.  Ignored for VLT/FORS2, because each
            chip is written to a separate file and the mask design is the same
            in both.

        Returns
        -------
        :class:`~pypeit.spectrographs.slitmask.SlitMask`
            The slit-mask design read from the file; the same object is
            assigned to :attr:`slitmask`.

        Raises
        ------
        PypeItError
            Raised if the file was not taken in MXU mode, or if it has no
            usable slits.
        """
        hdr = self.get_headarr(filename)[0]
        mode = hdr['HIERARCH ESO INS MODE']
        if mode != 'MXU':
            raise PypeItError(
                f'Slit-mask design information is only available for VLT/FORS2 MXU data; '
                f'{filename} was taken in {mode} mode.'
            )
        mask_id = str(hdr['HIERARCH ESO INS MASK ID']).lstrip('+')
        mask_posang = float(hdr['HIERARCH ESO INS MASK POSANG'])

        # Aperture numbers, from the cards with the slit RA
        aperture_ids = []
        for key in hdr.keys():
            match = re.fullmatch(r'ESO INS MOS(\d+) RA', key)
            if match is not None:
                aperture_ids.append(int(match.group(1)))
        aperture_ids = sorted(aperture_ids)

        slitid, align, ra, dec, length, width, posang, xpos, ypos, width_mm, names = \
            [], [], [], [], [], [], [], [], [], [], []
        for n in aperture_ids:
            card = f'HIERARCH ESO INS MOS{n}'
            shape = str(hdr[f'{card} SHAPE']).strip()
            if shape != 'STRAIGHT':
                log.warning(
                    f'VLT/FORS2 MXU aperture {n} has shape {shape}; only STRAIGHT slits are '
                    'included in the slit-mask design.'
                )
                continue
            slitid.append(n)
            ra.append(float(hdr[f'{card} RA']))
            dec.append(float(hdr[f'{card} DEC']))
            length.append(float(hdr[f'{card} LEN']))
            width.append(float(hdr[f'{card} WID']))
            posang.append(float(hdr[f'{card} POSANG']))
            xpos.append(float(hdr[f'{card} XPOS']))
            ypos.append(float(hdr[f'{card} YPOS']))
            width_mm.append(float(hdr[f'{card} WIDTH']))
            name_card = f'HIERARCH ESO INS TARG{n} NAME'
            names.append(None if name_card not in hdr else str(hdr[name_card]).strip())
            align.append(length[-1] <= 1. if names[-1] is None else names[-1] == 'refslit')

        if len(slitid) == 0:
            raise PypeItError(f'No usable MXU slits found in the header of {filename}.')

        slitid = np.array(slitid, dtype=int)
        align = np.array(align, dtype=bool)
        science = np.logical_not(align)
        ra = np.array(ra)
        dec = np.array(dec)
        length = np.array(length)
        width = np.array(width)
        posang = np.array(posang)
        xpos = np.array(xpos)
        ypos = np.array(ypos)
        width_mm = np.array(width_mm)

        # Slit corners in the focal plane (mm), with x along increasing
        # spatial pixel and y along the dispersion direction.  The order is
        # clockwise from the top-right corner, as expected by SlitMask.
        half_len = length * np.cos(np.radians(posang)) / 2. * self.focal_plane_scale / 1e3
        half_wid = width_mm / 2.
        x = -ypos
        corners = np.stack(
            [np.column_stack([x + half_len, xpos - half_wid]),
             np.column_stack([x - half_len, xpos - half_wid]),
             np.column_stack([x - half_len, xpos + half_wid]),
             np.column_stack([x + half_len, xpos + half_wid])], axis=1
        )

        # Sky PA of increasing spatial pixel.  INS MASK POSANG is not usable
        # for this: it is a null value (9999) in daytime calibration frames,
        # which are the frames used to trace the slits.  Instead, fit the
        # tangent-plane offsets of the slit centers as a rotation and scale
        # of their focal-plane positions:
        #   xi = a x - b y + c,  eta = b x + a y + d,
        # where (xi, eta) are the offsets to the east and north, and
        # (x, y) = (XPOS, YPOS).  +YPOS then points along (xi, eta) = (-b, a).
        if slitid.size < 2:
            raise PypeItError(
                f'At least two MXU slits are needed to orient the mask in {filename}.'
            )
        center = SkyCoord(np.mean(ra)*units.deg, np.mean(dec)*units.deg)
        offsets = SkyCoord(ra*units.deg, dec*units.deg).transform_to(center.skyoffset_frame())
        design = np.zeros((2*slitid.size, 4), dtype=float)
        design[0::2] = np.column_stack(
            [xpos, -ypos, np.ones(slitid.size), np.zeros(slitid.size)]
        )
        design[1::2] = np.column_stack(
            [ypos, xpos, np.zeros(slitid.size), np.ones(slitid.size)]
        )
        observed = np.empty(2*slitid.size, dtype=float)
        observed[0::2] = offsets.lon.to('arcsec').value
        observed[1::2] = offsets.lat.to('arcsec').value
        coeff = np.linalg.lstsq(design, observed, rcond=None)[0]
        rms = np.sqrt(np.mean((observed - design @ coeff)**2))
        if rms > 1.:
            log.warning(
                f'The MXU slit coordinates in {filename} are poorly described by a rotation and '
                f'scale of their mask positions (rms = {rms:.2f} arcsec); the slit-mask sky '
                'orientation may be inaccurate.'
            )
        # Increasing spatial pixel is along -YPOS
        posx_pa = (np.degrees(np.arctan2(-coeff[1], coeff[0])) + 180.) % 360.
        # Cross-check against the mask PA where it is recorded (science frames)
        if (
            mask_posang < 360.
            and np.absolute((posx_pa - mask_posang + 90. + 180.) % 360. - 180.) > 1.
        ):
            log.warning(
                f'The MXU mask orientation derived from the slit coordinates (posx_pa = '
                f'{posx_pa:.2f} deg) does not match INS MASK POSANG - 90 = '
                f'{(mask_posang - 90.) % 360.:.2f} deg in {filename}.'
            )
        slit_pa = (posx_pa + posang) % 360.

        # One expected object per science slit, at the slit center
        indx = np.where(science)[0]
        objnames = [
            f'{mask_id}_{slitid[i]}' if names[i] is None else f'{mask_id}_{slitid[i]}_{names[i]}'
            for i in indx
        ]
        objects = np.array([
            slitid[indx],
            np.zeros(indx.size, dtype=int),        # no object ID
            ra[indx],
            dec[indx],
            np.array(objnames, dtype=object),
            np.zeros(indx.size, dtype=float),      # no magnitude
            np.array(['None'] * indx.size, dtype=object),   # no magnitude band
            length[indx] / 2.,
            length[indx] / 2.
        ], dtype=object).T

        self.slitmask = SlitMask(
            corners, slitid=slitid, align=align, science=science,
            onsky=np.column_stack([ra, dec, length, width, slit_pa]), objects=objects,
            posx_pa=posx_pa, object_names=np.array(objnames),
            mask_radec=(np.mean(ra), np.mean(dec))
        )
        return self.slitmask

    def get_maskdef_slitedges(
        self, filename=None, det=None, debug=False, binning=None, trc_path=None
    ):
        r"""
        Provides the slit edges positions predicted by the MXU slit-mask design.

        The slit-mask design is read from the header of ``filename`` using
        :func:`get_slitmask`.  The spatial position of each slit center is
        predicted from its focal-plane position, :math:`x = -{\rm YPOS}` in mm
        (see :func:`get_slitmask`), using the world-coordinate reference pixel
        of the frame, which marks the optical axis (:math:`{\rm YPOS} = 0`):

        .. math::

            s_{\rm cen} = ({\rm CRPIX2} - 1) - r_0
                            + x\, \frac{10^3}{f\, p\, b_{\rm spat}}

        where :math:`r_0` is the first raw row of the data section, :math:`f`
        is :attr:`focal_plane_scale` (micron per arcsec), :math:`p` is the
        unbinned platescale (arcsec per pixel), and :math:`b_{\rm spat}` is the
        spatial binning.  The edges are offset from the center by half the
        projected slit length, :math:`\pm {\rm LEN} \cos({\rm POSANG}) / 2`.
        This relies on the spatial direction being along the raw rows
        (``specaxis = 1``) without a flip, as for both FORS2 chips.  Any
        residual offset and scale (e.g., from field distortion) is removed by
        the cross-correlation in
        :func:`~pypeit.edgetrace.EdgeTraceSet.maskdesign_matching`.

        Following the convention of the other spectrographs, both edges of
        slits whose predicted centers fall off the detector, and of the
        alignment (reference) slits, which are too short to trace, are set to
        -1.  Slits that straddle the detector edge have their off-detector edge
        moved to the detector edge.

        Parameters
        ----------
        filename : :obj:`str`, :obj:`list`, optional
            Name of the raw file (or a list of files, in which case the first
            is used) with the slit-mask design in its header; this is
            typically the first trace (flat-field) frame.  Required.
        det : :obj:`int`, optional
            1-indexed detector number.  Each FORS2 chip is written to a
            separate file, so this is only used to read the detector
            parameters from ``filename``.
        debug : :obj:`bool`, optional
            Print the predicted edges for all slits.
        binning : :obj:`str`, optional
            Comma-separated binning of the trace image, spectral then spatial.
            If None, it is read from the header of ``filename``.
        trc_path : :obj:`str`, optional
            Directory with the trace files, used if ``filename`` does not
            include the path.

        Returns
        -------
        left_edges : `numpy.ndarray`_
            Predicted spatial pixel of the left (bottom) edge of each slit in
            :attr:`slitmask`; -1 if the slit is not expected on the detector.
        right_edges : `numpy.ndarray`_
            Predicted spatial pixel of the right (top) edge of each slit; -1
            if the slit is not expected on the detector.
        sortindx : `numpy.ndarray`_
            Indices that order the slits in :attr:`slitmask` from left to
            right in the PypeIt orientation.
        slitmask : :class:`~pypeit.spectrographs.slitmask.SlitMask`
            The slit-mask design read from ``filename``.
        """
        if filename is None:
            raise PypeItError(
                'A raw VLT/FORS2 MXU file must be provided to predict the slit edges.'
            )
        _filename = Path(filename[0] if isinstance(filename, list) else filename)
        if not _filename.exists() and trc_path is not None:
            _filename = Path(trc_path) / _filename
        self.get_slitmask(_filename)

        # Detector geometry: spatial pixel 0 is the first raw row of the data
        # section
        detpar, _, hdu, _, rawdatasec_img, _ = self.get_rawimage(
            _filename, 1 if det is None else det
        )
        data_rows = np.where(np.any(rawdatasec_img > 0, axis=1))[0]
        first_row = data_rows[0]
        nspat = data_rows.size
        crpix2 = hdu[0].header['CRPIX2']
        _binning = self.get_meta_value(self.get_headarr(hdu), 'binning') \
                    if binning is None else binning
        _, bin_spat = parse.parse_binning(_binning)
        # Focal-plane mm to binned spatial pixels
        mm_to_pix = 1e3 / self.focal_plane_scale / (detpar['platescale'] * bin_spat)

        centers = (crpix2 - 1 - first_row) + self.slitmask.center[:,0] * mm_to_pix
        half_length = self.slitmask.length / 2. * mm_to_pix
        left_edges = centers - half_length
        right_edges = centers + half_length

        # Slits not expected on this detector
        off = (centers < 0) | (centers > nspat - 1) | self.slitmask.alignment_slit
        left_edges[off] = -1
        right_edges[off] = -1
        # Slits straddling the detector edges
        left_edges[np.logical_not(off) & (left_edges < 0)] = 0
        right_edges[np.logical_not(off) & (right_edges > nspat - 1)] = nspat - 1

        # Order from left to right; spatial pixel increases with x
        sortindx = np.argsort(self.slitmask.center[:,0], kind='stable')

        log.info(
            f'{np.sum(np.logical_not(off))} of the {self.slitmask.nslits} MXU slits are expected '
            f'on {hdu[0].header["EXTNAME"]}.'
        )
        if debug:
            log.info('Slit   left edge   right edge')
            for i in sortindx:
                log.info(
                    f'{self.slitmask.slitid[i]:4d} {left_edges[i]:11.1f} {right_edges[i]:12.1f}'
                )

        return left_edges, right_edges, sortindx, self.slitmask

    # TODO -- Convert this into get_comb_group()
    def parse_dither_pattern(self, file_list, ext=None):
        """
        Parse headers from a file list to determine the dither pattern.

        Parameters
        ----------
        file_list (list of strings):
            List of files for which dither pattern is desired
        ext (int, optional):
            Extension containing the relevant header for these files. Default=None. If None, code uses
            self.primary_hdrext

        Returns
        -------
        dither_pattern, dither_id, offset_arcsec

        dither_pattern (str `numpy.ndarray`_):
            Array of dither pattern names
        dither_id (str `numpy.ndarray`_):
            Array of dither pattern IDs
        offset_arc (float `numpy.ndarray`_):
            Array of dither pattern offsets
        """
        nfiles = len(file_list)
        offset_arcsec = np.zeros(nfiles)
        dither_pattern = None
        dither_id = None
        for ifile, file in enumerate(file_list):
            hdr = fits.getheader(file, self.primary_hdrext if ext is None else ext)
            try:
                ra, dec = meta.convert_radec(self.get_meta_value(hdr, 'ra', no_fussing=True),
                                    self.get_meta_value(hdr, 'dec', no_fussing=True))
            except:
                log.warning('Encounter invalid value of your coordinates. Give zeros for both RA and DEC. Check that this does not cause problems with the offsets')
                ra, dec = 0.0, 0.0
            if ifile == 0:
                coord_ref = SkyCoord(ra*units.deg, dec*units.deg)
                offset_arcsec[ifile] = 0.0
                # ESOs position angle appears to be the negative of the canonical astronomical convention
                posang_ref = -(hdr['HIERARCH ESO INS SLIT POSANG']*units.deg)
                posang_ref_rad = posang_ref.to('radian').value
                # Unit vector pointing in direction of slit PA
                u_hat_slit = np.array([np.sin(posang_ref), np.cos(posang_ref)]) # [u_hat_ra, u_hat_dec]
            else:
                coord_this = SkyCoord(ra*units.deg, dec*units.deg)
                posang_this = coord_ref.position_angle(coord_this).to('deg')
                separation  = coord_ref.separation(coord_this).to('arcsec').value
                ra_off, dec_off = coord_ref.spherical_offsets_to(coord_this)
                u_hat_this  = np.array([ra_off.to('arcsec').value/separation, dec_off.to('arcsec').value/separation])
                dot_product = np.dot(u_hat_slit, u_hat_this)
                if not np.isclose(np.abs(dot_product),1.0, atol=1e-2):
                    raise PypeItError(
                        'The slit appears misaligned with the angle between the coordinates: '
                        f'dot_product={dot_product:7.5f}\n'
                        f'The position angle in the headers {posang_this:5.3f} differs from that '
                        f'computed from the coordinates {posang_ref:5.3f}'
                    )
                offset_arcsec[ifile] = separation*np.sign(dot_product)

#            dither_id.append(hdr['FRAMEID'])
#            offset_arcsec[ifile] = hdr['YOFFSET']
        return dither_pattern, dither_id, offset_arcsec
