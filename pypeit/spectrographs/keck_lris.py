"""
Module for LRIS specific methods.

.. include:: ../include/links.rst
"""
from pathlib import Path

from IPython import embed

import numpy as np

from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord 
from astropy import units

from pypeit import log
from pypeit import PypeItError
from pypeit import telescopes
from pypeit import utils
from pypeit import io
from pypeit.core import parse
from pypeit.core import framematch
from pypeit.core import standard
from pypeit.spectrographs import spectrograph
from pypeit.spectrographs.keck_utils import koa_qlview_header_fields
from pypeit.spectrographs import slitmask
from pypeit.images import detector_container
from pypeit import dataPaths
from pypeit.par import parset


class KeckLRISSpectrograph(spectrograph.Spectrograph):
    """
    Child to handle Keck/LRIS specific code
    """
    ndet = 2
    telescope = telescopes.KeckTelescopePar()
    url = 'https://www2.keck.hawaii.edu/inst/lris/'

    def check_spectrograph(self, filename):
        """
        Check that the selected spectrograph is the correct one for the input data.

        Args:
            filename (:obj:`str`): File to use when determining if the input spectrograph is the correct one.

        """
        instrume = self.get_meta_value(filename, 'instrument')

        if 'keck_lris_red' in self.name and instrume != 'LRIS':
            raise PypeItError('This is not the correct spectrograph. You may want to use keck_lris_blue instead.')
        elif 'keck_lris_blue' in self.name and instrume == 'LRIS':
            raise PypeItError('This is not the correct spectrograph. You may want to use keck_lris_red instead.')

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.
        
        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        # Set wave tilts order
        par['calibrations']['slitedges']['edge_thresh'] = 15.
        par['calibrations']['slitedges']['fit_order'] = 3
        par['calibrations']['slitedges']['sync_center'] = 'gap'
        # TODO: I had to increase this from 1. to 2. to deal with
        # Keck_LRIS_red/multi_1200_9000_d680_1x2/ . May need a
        # different solution given that this is binned data and most of
        # the data in the dev suite is unbinned.
        # lris alignment boxes are typically 4 arcsec
        par['calibrations']['slitedges']['minimum_slit_length_sci'] = 5.
        # Remove slits that are too short
        par['calibrations']['slitedges']['minimum_slit_length'] = 3.
        # 1D wavelengths
        par['calibrations']['wavelengths']['sigdetect'] = 10.0
        par['calibrations']['wavelengths']['rms_thresh_frac_fwhm'] = 0.05  # Might be grism dependent
        par['calibrations']['wavelengths']['n_first'] = 3
        par['calibrations']['wavelengths']['n_final'] = 5
        # Set the default exposure time ranges for the frame typing
        par['calibrations']['biasframe']['exprng'] = [None, 1]
        par['calibrations']['darkframe']['exprng'] = [999999, None]     # No dark frames
        par['calibrations']['pinholeframe']['exprng'] = [999999, None]  # No pinhole frames
        par['calibrations']['pixelflatframe']['exprng'] = [0, 60]
        par['calibrations']['traceframe']['exprng'] = [0, 60]
        par['calibrations']['illumflatframe']['exprng'] = [0, 60]
        par['calibrations']['slitless_pixflatframe']['exprng'] = [0, 60]
        par['calibrations']['standardframe']['exprng'] = [1, 61]

        # Set default processing for slitless_pixflat
        par['calibrations']['slitless_pixflatframe']['process']['scale_to_mean'] = True

        # Turn off flat illumination fine correction (it's more often bad than good)
        par['calibrations']['flatfield']['slit_illum_finecorr'] = False

        # Flexure
        # Always correct for spectral flexure, starting with default parameters
        par['flexure']['spec_method'] = 'boxcar'
        # Always correct for spatial flexure on science images
        # TODO -- Decide whether to make the following defaults
        #   May not want to do them for LongSlit
        par['scienceframe']['process']['spat_flexure_method'] = "detector"
        par['calibrations']['standardframe']['process']['spat_flexure_method'] = "detector"

        par['scienceframe']['exprng'] = [61, None]


        # If telluric is triggered
        par['sensfunc']['IR']['telgridfile'] = 'TellPCA_3000_26000_R10000.fits'

        return par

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

        # Adjust parameters based on settings used
        decker = self.get_meta_value(inp, 'decker')
        binning = self.get_meta_value(inp, 'binning')

        # Ignore PCA if longslit
        #  This is a little risky as a user could put long into their maskname
        #  But they would then need to over-ride in their PypeIt file
        if 'long' in decker:
            par['calibrations']['slitedges']['sync_predict'] = 'nearest'
            # The long slit leaves only one slit edge on each detector, so the
            # spatial flexure is measured from the refined position of that
            # edge, relative to the traced edge.  The traced edge must
            # therefore be at the steepest flux gradient.
            par['calibrations']['slitedges']['refine_edges'] = True
            # This might only be required for det=2, but we'll see..
            # TODO: Why is this here and not in KeckLRISRSpectrograph???
            if self.name == 'keck_lris_red':
                par['calibrations']['slitedges']['edge_thresh'] = 1000.
            elif self.name == 'keck_lris_red_mark4':
                # The trace flat is brighter just inside the slit ends.  With
                # the default threshold (20), the rise of this bright rim can
                # be detected as a slit edge, and the real slit end is then
                # replaced by an edge inserted several pixels inside the slit.
                # The spurious edges have a significance of up to about 200,
                # and the real ones of more than 500; with 1000, the real
                # edges can be lost.
                par['calibrations']['slitedges']['edge_thresh'] = 300.

        # Wave FWHM
        bin_spec, _ = parse.parse_binning(binning)
        par['calibrations']['wavelengths']['fwhm'] = 8.0 / bin_spec
        # Arc lamps list from header
        par['calibrations']['wavelengths']['lamps'] = ['use_header']

        # spatial flexure maxshift for non-longslit
        if 'long' not in decker:
            par['scienceframe']['process']['spat_flexure_maxlag'] = 10

        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        self.meta = {}
        # Required (core)
        self.meta['ra'] = dict(card=None, compound=True)
        self.meta['dec'] = dict(card=None, compound=True)
        self.meta['target'] = dict(ext=0, card='TARGNAME')
        self.meta['decker'] = dict(ext=0, card='SLITNAME')
        self.meta['binning'] = dict(card=None, compound=True)
        # 
        self.meta['mjd'] = dict(card=None, compound=True)
        self.meta['exptime'] = dict(ext=0, card='ELAPTIME')
        self.meta['airmass'] = dict(ext=0, card='AIRMASS')
        # Extras for config and frametyping
        self.meta['dichroic'] = dict(ext=0, card='DICHNAME')
        self.meta['hatch'] = dict(ext=0, card='TRAPDOOR')
        # Red only, but grabbing here
        self.meta['dispangle'] = dict(ext=0, card='GRANGLE', rtol=1e-2)
        self.meta['cenwave'] = dict(card=None, compound=True, rtol=1e-3)
        self.meta['frameno'] = dict(ext=0, card='FRAMENO')
        self.meta['instrument'] = dict(ext=0, card='INSTRUME')

        # Extras for pypeit file
        self.meta['dateobs'] = dict(card=None, compound=True)
        self.meta['amp'] = dict(ext=0, card='NUMAMPS')
        self.meta['object'] = dict(ext=0, card='OBJECT')

        # Lamps
        # similar approach to DEIMOS
        self.meta['lampstat01'] = dict(card=None, compound=True)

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
        # LRIS sometime misses RA and/or Dec in the header. When this happens, set them to 0
        if meta_key == 'ra':
            if headarr[0].get('RA') is None:
                log.warning('Keyword RA not found in header. Setting to 0')
                return '00:00:00.00'
            else:
                return headarr[0]['RA']
        elif meta_key == 'dec':
            if headarr[0].get('DEC') is None:
                log.warning('Keyword DEC not found in header. Setting to 0')
                return '+00:00:00.0'
            else:
                return headarr[0]['DEC']
        elif meta_key == 'binning':
            binspatial, binspec = parse.parse_binning(headarr[0]['BINNING'])
            binning = parse.binning2string(binspec, binspatial)
            return binning
        elif meta_key == 'cenwave':
            # it may happen that cenwave is zero in the header
            return headarr[0]['WAVELEN'] if headarr[0]['WAVELEN'] > 0. else 0.1
        elif meta_key == 'mjd':
            if headarr[0].get('MJD-OBS') is not None:
                return headarr[0]['MJD-OBS']
            elif headarr[0].get('UTC') is not None or headarr[0].get('UT') is not None:
                ut = headarr[0].get('UTC') if headarr[0].get('UTC') is not None else headarr[0].get('UT')
                if headarr[0].get('DATE-OBS') is not None:
                    return Time('{}T{}'.format(headarr[0]['DATE-OBS'], ut)).mjd
                elif headarr[0].get('DATE') is not None:
                    # LRIS sometime has a duplicate DATE card. The first one is the date of the
                    # file creation and the second one is the date of the observation.
                    # We want the second one. Find it by looking for the date string without "T"
                    dd = np.where([headarr[0].cards[i][0] == 'DATE' and 'T' not in headarr[0].cards[i][1]
                                   for i in range(len(headarr[0].cards))])[0]
                    if dd.size > 0:
                        date = headarr[0].cards[dd[0]][1]
                        return Time('{}T{}'.format(date, ut)).mjd
                    else:
                        # this is most likely not the obs date+time, but the date+time the file
                        # was created, which should be very close to the obs time
                        return Time(headarr[0]['DATE']).mjd
        elif meta_key == 'dateobs':
            if headarr[0].get('DATE-OBS') is not None:
                return headarr[0]['DATE-OBS']
            elif headarr[0].get('DATE') is not None:
                return headarr[0]['DATE'].split('T')[0]
        elif meta_key == 'lampstat01':
            # lamp status header keywords
            lamp_keys = ['MERCURY', 'NEON', 'ARGON', 'CADMIUM', 'ZINC', 'HALOGEN',
                         'KRYPTON', 'XENON', 'FEARGON', 'DEUTERI']
            # pypeit lamp names
            lamp_names = np.array(['HgI', 'NeI', 'ArI', 'CdI', 'ZnI', 'Halogen', 'KrI', 'XeI', 'FeAr', '2H'])

            # lamps header keywords changed over time. We know when the change happened ("2014-02-15"),
            # but will try to not use the date and instead look for the latest keyword.
            # old keyword looks like LAMPS = '0,0,0,0,0,1', which refers to 'MERCURY,NEON,ARGON,CADMIUM,ZINC,HALOGEN'
            # from https://www2.keck.hawaii.edu/inst/lris/instrument_key_list.html
            old_lamp_status = np.array(headarr[0].get('LAMPS').split(','), dtype=int).astype(bool) \
                if headarr[0].get('LAMPS') is not None else None
            new_lamp_status = np.array([headarr[0].get(k) == 'on' for k in lamp_keys])
            where_on = np.where(new_lamp_status)[0] if old_lamp_status is None else np.where(old_lamp_status)[0]
            if where_on.size > 0:
                return ' '.join(lamp_names[where_on])

            # dome flat header keywords changed over time, but it's not clear-cut the date of the change.
            # We check if the latest keyword is present, and if not, we assume it's the old one.
            elif headarr[0].get('FLAMP1') is not None or headarr[0].get('FLAMP2') is not None:
                if headarr[0].get('FLAMP1') == 'on' or headarr[0].get('FLAMP2') == 'on':
                    return 'on'
                else:
                    return 'off'
            elif headarr[0].get('FLIMAGIN') is not None or headarr[0].get('FLSPECTR') is not None:
                if headarr[0].get('FLIMAGIN') == 'on' or headarr[0].get('FLSPECTR') == 'on':
                    return 'on'
                else:
                    return 'off'
            else:
                return 'off'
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
        return super().configuration_keys() + ['amp', 'binning']

    def config_independent_frames(self):
        """
        Define frame types that are independent of the fully defined
        instrument configuration.

        Bias and dark frames are considered independent of a configuration,
        but the DATE-OBS keyword is used to assign each to the most-relevant
        configuration frame group. See
        :func:`~pypeit.metadata.PypeItMetaData.set_configurations`.

        Returns:
            :obj:`dict`: Dictionary where the keys are the frame types that
            are configuration independent and the values are the metadata
            keywords that can be used to assign the frames to a configuration
            group.
        """
        return {'bias': ['amp', 'binning', 'dateobs'], 'dark': ['amp', 'binning', 'dateobs'],
                'slitless_pixflat': ['amp', 'binning', 'dateobs', 'dispname', 'dichroic']}

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        Returns:
            :obj:`list`: The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        return super().pypeit_file_keys() + ['hatch', 'lampstat01', 'dateobs', 'utc', 'frameno']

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
        # good exposures
        good_exp = framematch.check_frame_exptime(fitstbl['exptime'], exprng) & (fitstbl['decker'] != 'GOH_LRIS')
        # no images
        no_img = np.array([d not in ['Mirror', 'mirror', 'clear'] for d in fitstbl['dispname']])

        # Check frame type
        if ftype == 'science':
            return good_exp & self.lamps(fitstbl, 'off') & (fitstbl['hatch'] == 'open') & no_img
        if ftype == 'standard':
            std = np.zeros(len(fitstbl), dtype=bool)
            if 'ra' in fitstbl.keys() and 'dec' in fitstbl.keys():
                std = np.array([
                    standard.get_archive_standard(ra, dec, tol=10., check=True)
                    for ra, dec in zip(fitstbl['ra'], fitstbl['dec'])
                ])
            return good_exp & self.lamps(fitstbl, 'off') & (fitstbl['hatch'] == 'open') & no_img & std
        if ftype == 'bias':
            return good_exp & self.lamps(fitstbl, 'off') & (fitstbl['hatch'] == 'closed')
        if ftype == 'slitless_pixflat':
            # these are sky flats, like science but without the slitmask
            return (good_exp & self.lamps(fitstbl, 'off') &
                    (fitstbl['hatch'] == 'open') & no_img & (fitstbl['decker'] == 'direct'))
        if ftype in ['pixelflat', 'trace', 'illumflat']:
            # Allow for dome or internal
            good_dome = self.lamps(fitstbl, 'dome') & (fitstbl['hatch'] == 'open')
            good_internal = self.lamps(fitstbl, 'internal') & (fitstbl['hatch'] == 'closed')
            # attempt at identifying sky flats (not robust, but better than nothing)
            # they are basically science frames, so we look for "sky" words in the header
            is_sky = self.lamps(fitstbl, 'off') & (fitstbl['hatch'] == 'open')
            # look for specific words in the target or object header keywords
            words_to_search = ['sky', 'blank', 'twilight', 'twiflat', 'twi flat']
            for i, row in enumerate(fitstbl):
                in_target = False
                if row['target'] is not None:
                    if np.any([w in row['target'].lower() for w in words_to_search]):
                        in_target = True
                in_object = False
                if row['object'] is not None:
                    if np.any([w in row['object'].lower() for w in words_to_search]):
                        in_object = True
                is_sky[i] = in_target or in_object
            # put together the sky flats requirement
            sky_flat = is_sky & (fitstbl['decker'] != 'direct')
            # Flats and trace frames are typed together
            return good_exp & (good_dome + good_internal + sky_flat) & no_img
        if ftype in ['pinhole', 'dark']:
            # Don't type pinhole or dark frames
            return np.zeros(len(fitstbl), dtype=bool)
        if ftype in ['arc', 'tilt']:
            return good_exp & self.lamps(fitstbl, 'arcs') & (fitstbl['hatch'] == 'closed') & no_img

        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)

    def vet_assigned_ftypes(self, type_bits, fitstbl):
        """

        NOTE: this function should only be called when running pypeit_setup,
        in order to not overwrite any user-provided frame types.

        This method checks the assigned frame types for consistency.
        For frames that are assigned both the science and standard types,
        this method chooses the one that is most likely, by checking if the
        frames are within 10 arcmin of a listed standard star.

        In addition, for this instrument, if a frame is assigned both a
        pixelflat and slitless_pixflat type, the pixelflat type is removed.
        NOTE: if the same frame is assigned to multiple configurations, this
        method will remove the pixelflat type for all configurations, i.e.,
        it is not possible to use slitless_pixflat type for one calibration group
        and pixelflat for another.

        Args:
            type_bits (`numpy.ndarray`_):
                Array with the frame types assigned to each frame.
            fitstbl (:class:`~pypeit.metadata.PypeItMetaData`):
                The class holding the metadata for all the frames.

        Returns:
            `numpy.ndarray`_: The updated frame types.

        """
        type_bits = super().vet_assigned_ftypes(type_bits, fitstbl)

        # If both pixelflat and slitless_pixflat are assigned to the same frame, remove pixelflat

        # where slitless_pixflat is assigned
        slitless_idx = fitstbl.type_bitmask.flagged(type_bits, flag='slitless_pixflat')
        # where pixelflat is assigned
        pixelflat_idx = fitstbl.type_bitmask.flagged(type_bits, flag='pixelflat')

        # find configurations where both pixelflat and slitless_pixflat are assigned
        pixflat_match = np.zeros(len(fitstbl), dtype=bool)

        for f, frame in enumerate(fitstbl):
            if pixelflat_idx[f]:
                match_config_values = []
                for slitless in fitstbl[slitless_idx]:
                    match_config_values.append(np.all([frame[c] == slitless[c]
                                                       for c in self.config_independent_frames()['slitless_pixflat']]))
                pixflat_match[f] = np.any(match_config_values)

        # remove pixelflat from the type_bits
        type_bits[pixflat_match] = fitstbl.type_bitmask.turn_off(type_bits[pixflat_match], 'pixelflat')

        return type_bits
  
    def lamps(self, fitstbl, status):
        """
        Check the lamp status.

        Args:
            fitstbl (`astropy.table.Table`_):
                The table with the fits header meta data.
            status (:obj:`str`):
                The status to check. Can be ``'off'``, ``'arcs'``, or
                ``'dome'``.

        Returns:
            `numpy.ndarray`_: A boolean array selecting fits files that meet
            the selected lamp status.

        Raises:
            ValueError:
                Raised if the status is not one of the valid options.
        """
        if status == 'off':
            # Check if all are off
            return fitstbl['lampstat01'] == 'off'
        elif status == 'arcs':
            # Check if any arc lamps are on
            return np.array([lamp not in ['Halogen', '2H', 'on', 'off'] for lamp in fitstbl['lampstat01']])
        elif status == 'dome':
            # Check if any dome lamps are on
            return fitstbl['lampstat01'] == 'on'

        elif status == 'internal':
            return np.array([lamp in ['Halogen', '2H'] for lamp in fitstbl['lampstat01']])
        else:
            raise PypeItError(f"Bad status option! {status}")

        raise ValueError('No implementation for status = {0}'.format(status))

    def get_lamps(self, fitstbl):
        """
        Extract the list of arc lamps used from header

        Args:
            fitstbl (`astropy.table.Table`_):
                The table with the metadata for one or more arc frames.

        Returns:
            lamps (:obj:`list`) : List used arc lamps

        """
        lamps = [f'{lamp}' for lamp in np.unique(np.concatenate([lname.split() for lname in fitstbl['lampstat01']]))]
        # sometimes the flat lamps keyword are set ON for arc frames, remove them to avoid crashes in wavecalib
        flat_lamps = ['Halogen', '2H']
        for fl in flat_lamps:
            if fl in lamps:
                lamps.remove(fl)
        return lamps

    def get_rawimage(self, raw_file, det):
        """
        Read raw images and generate a few other bits and pieces
        that are key for image processing.

        Based on readmhdufits.pro

        Parameters
        ----------
        raw_file : :obj:`str`
            File to read
        det : :obj:`int`
            1-indexed detector to read

        Returns
        -------
        detector_par : :class:`pypeit.images.detector_container.DetectorContainer`
            Detector metadata parameters.
        raw_img : `numpy.ndarray`_
            Raw image for this detector.
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file
        exptime : :obj:`float`
            Exposure time read from the file header
        rawdatasec_img : `numpy.ndarray`_
            Data (Science) section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        oscansec_img : `numpy.ndarray`_
            Overscan section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        """
        fil = utils.find_single_file(f'{raw_file}*', required=True)

        # Read
        log.info(f'Reading LRIS file: {fil}')
        hdu = io.fits_open(fil)
        head0 = hdu[0].header

        # Get post, pre-pix values
        precol = head0['PRECOL']
        postpix = head0['POSTPIX']
        preline = head0['PRELINE']
        postline = head0['POSTLINE']

        # get the x and y binning factors...
        binning = head0['BINNING']
        xbin, ybin = [int(ibin) for ibin in binning.split(',')]

        # First read over the header info to determine the size of the output array...
        extensions = []
        for kk, ihdu in enumerate(hdu):
            if 'VidInp' in ihdu.name:
                extensions.append(kk)
        n_ext = len(extensions)
        xcol = np.zeros(n_ext, dtype=int)
        xmax = 0
        ymax = 0
        xmin = 10000
        ymin = 10000
        xmins = np.zeros(n_ext, dtype=int)
        xmaxs = np.zeros(n_ext, dtype=int)
        ymins = np.zeros(n_ext, dtype=int)
        ymaxs = np.zeros(n_ext, dtype=int)

        for i, ext in enumerate(extensions):

            theader = hdu[ext].header
            detsec = theader['DETSEC']
            if detsec != '0':
                # parse the DETSEC keyword to determine the size of the array.
                x1, x2, y1, y2 = np.array(parse.load_sections(detsec, fmt_iraf=False)).flatten()

                # find the range of detector space occupied by the data
                # [xmin:xmax,ymin:ymax]
                xt = max(x2, x1)
                xmaxs[i] = max(xt, xmax)
                yt = max(y2, y1)
                ymaxs[i] = max(yt, ymax)

                # find the min size of the array
                xt = min(x1, x2)
                xmins[i] = min(xmin, xt)
                yt = min(y1, y2)
                ymins[i] = min(ymin, yt)
                # Save
                xcol[i] = xt

        # Deal with detectors
        if det in [1, 2]:
            n_ext = n_ext // 2
            det_idx = np.arange(n_ext, dtype=int) + (det - 1) * n_ext
            xmin = min(xmins[det_idx])
            xmax = max(xmaxs[det_idx])
            ymin = min(ymins[det_idx])
            ymax = max(ymaxs[det_idx])
        elif det is None:
            det_idx = np.arange(n_ext).astype(int)
            xmin = min(xmins)
            xmax = max(xmaxs)
            ymin = min(ymins)
            ymax = max(ymaxs)
        else:
            raise ValueError('Bad value for det')

        # determine the output array size...
        nx = xmax - xmin + 1
        ny = ymax - ymin + 1

        # change size for binning...
        nx = nx // xbin
        ny = ny // ybin

        # Update PRECOL and POSTPIX
        precol = precol // xbin
        postpix = postpix // xbin

        # change size for pre/postscan...
        nx += n_ext * (precol + postpix)
        ny += preline + postline

        # allocate output arrays...
        array = np.zeros((nx, ny))
        order = np.argsort(xcol)
        rawdatasec_img = np.zeros_like(array, dtype=int)
        oscansec_img = np.zeros_like(array, dtype=int)

        # insert extensions into calibration image...
        for amp, i in enumerate(order[det_idx]):

            # grab complete extension...
            data, predata, postdata, x1, y1 = lris_read_amp(hdu, i + 1)

            # insert predata...
            buf = predata.shape
            nxpre = buf[0]
            xs = amp * precol
            xe = xs + nxpre
            # predata (ignored)
            array[xs:xe, :] = predata

            # insert data...
            buf = data.shape
            nxdata = buf[0]
            xs = n_ext * precol + amp * nxdata  # (x1-xmin)/xbin
            xe = xs + nxdata
            array[xs:xe, :] = data
            rawdatasec_img[xs:xe, preline:ny-postline] = amp+1

            # ; insert postdata...
            buf = postdata.shape
            nxpost = buf[0]
            xs = nx - n_ext * postpix + amp * postpix
            xe = xs + nxpost
            array[xs:xe, :] = postdata
            oscansec_img[xs:xe, preline:ny-postline] = amp+1

        # Need the exposure time
        exptime = hdu[self.meta['exptime']['ext']].header[self.meta['exptime']['card']]
        # Return
        return self.get_detector_par(det if det is not None else 1, hdu=hdu), \
                array.T, hdu, exptime, rawdatasec_img.T, oscansec_img.T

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
                the header must contain the ``INSTRUME``, ``DETECTOR``,
                ``GRANAME``, ``GRISNAME``, and ``SLITNAME`` header cards. If
                provided, this must also contain the header cards provided by
                ``extra_header_cards``.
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
        _extra_header_cards = ['GRANAME', 'GRISNAME', 'SLITNAME']
        if extra_header_cards is not None:
            _extra_header_cards += extra_header_cards
        return super().subheader_for_spec(row_fitstbl, raw_header,
                                          extra_header_cards=_extra_header_cards,
                                          allow_missing=allow_missing)

    def get_slitmask(self, filename:str, det:int=1):
        """
        Parse the slitmask data from a raw file into :attr:`slitmask`, a
        :class:`~pypeit.spectrographs.slitmask.SlitMask` object.

        Parameters
        ----------
        filename : :obj:`str`
            Name of the file to read.
        det : :obj:`int`, optional
            1-indexed detector number to read the slitmask for.  Ignored for
            Keck/LRIS.

        Returns
        -------
        :class:`~pypeit.spectrographs.slitmask.SlitMask`
            The slitmask data read from the file. The returned object is the
            same as :attr:`slitmask`.
        """
        self.slitmask = slitmask.load_keck_deimoslris(filename, self.name)
        return self.slitmask

    def get_maskdef_slitedges(self, filename:str=None, det:1=None, debug:bool=None, 
                              binning:str=None, trc_path:str=None):
        """
        Provides the slit edges positions predicted by the slitmask design.

        If not already instantiated, the :attr:`slitmask`, :attr:`amap`, and
        :attr:`bmap` attributes are instantiated; in this case, a file must be
        provided.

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
        # Re-initiate slitmask
        if filename is not None:
            self.get_slitmask(filename)
        else:
            raise PypeItError('The name of a science file should be provided for the mask info')

        if self.slitmask is None:
            raise PypeItError('Unable to read slitmask design info. Provide a file.')

        platescale = self.get_detector_par(det=1)['platescale']


        hdu = io.fits_open(filename)
        binning = self.get_meta_value(self.get_headarr(hdu), 'binning')
        _, bin_spat = parse.parse_binning(binning)

        # Slit center
        slit_coords = SkyCoord(ra=self.slitmask.onsky[:,0], 
                               dec=self.slitmask.onsky[:,1], unit='deg')
        mask_coord = SkyCoord(ra=self.slitmask.mask_radec[0],
                              dec=self.slitmask.mask_radec[1], unit='deg')

        # build an array of values containing the bottom (right) edge of the slits
        # starting edge
        left_edges = []
        #for islit in x_order:
        for islit in range(self.slitmask.nslits):
            sep = mask_coord.separation(slit_coords[islit])
            PA = mask_coord.position_angle(slit_coords[islit])
            #
            alpha = sep.to('arcsec') * np.cos(PA-self.slitmask.posx_pa*units.deg)
            #delta = sep.to('arcsec') * np.sin(PA-self.slitmask.posx_pa*units.deg)
            dx_pix = (alpha.value-self.slitmask.onsky[islit,2]/2.) / (platescale*bin_spat)
            # target is the slit number
            left_edges.append(np.round(dx_pix))
        left_edges = np.array(left_edges, dtype=int)

        # Build up the right edges
        right_edges = left_edges + np.round(
            self.slitmask.onsky[:,2]/(platescale*bin_spat)).astype(int)

        # Center of slit
        centers = (left_edges + right_edges)/2.

        # TODO: All the if/else stuff below is why we have different classes!

        # Trim down by detector
        # TODO -- Deal with Mark4
        if self.name == 'keck_lris_red_mark4':
            max_spat = 4112//bin_spat
        else:
            max_spat = 2048//bin_spat
        if det == 1:
            if self.name == 'keck_lris_red':
                good = centers < 0.
                xstart = max_spat + 160//bin_spat  # The 160 is for the chip gap
            elif self.name == 'keck_lris_blue':
                good = centers < 0.
                xstart = max_spat + 30//bin_spat
            elif self.name == 'keck_lris_red_mark4':
                xstart = 2073//bin_spat
                good = centers < max_spat # No chip gap
            else:
                raise PypeItError(f'Not ready to use slitmasks for {self.name}.  Develop it!')
        else:
            if self.name in ['keck_lris_red', 'keck_lris_blue']:
                good = centers >= 0.
                xstart = -48//bin_spat
            else:             
                raise PypeItError(f'Not ready to use slitmasks for {self.name}.  Develop it!')
        left_edges += xstart
        right_edges += xstart
        left_edges[~good] = -1

        # Toss any left edges off the right-side of the detector
        keep = left_edges < max_spat
        left_edges[~keep] = -1

        right_edges[left_edges == -1] = -1
        # Deal with right edge off the detector
        for islit in range(self.slitmask.nslits):
            if left_edges[islit] != -1 and right_edges[islit] > max_spat:
                right_edges[islit] = max_spat
        # Now the left
        for islit in range(self.slitmask.nslits):
            if right_edges[islit] != -1 and left_edges[islit] < 0:
                left_edges[islit] = 0

        # Order from left to right
        # Highest x is leftmost on DET=1
        x_order = np.argsort(self.slitmask.corners[:,1,0])
        sortindx = x_order[::-1]

        # Return
        return left_edges.astype(float), right_edges.astype(float), sortindx, self.slitmask


class KeckLRISBSpectrograph(KeckLRISSpectrograph):
    """
    Child to handle Keck/LRISb specific code
    """

    name = 'keck_lris_blue'
    camera = 'LRISb'
    header_name = 'LRISBLUE'
    supported = True
    comment = 'Blue camera; Current FITS file format; used from May 2009, see :doc:`lris`'
    
    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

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
        # Binning
        # TODO: Could this be detector dependent?
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')

        # Detector 1
        detector_dict1 = dict(
            binning         = binning,
            det             = 1,
            dataext         = 1,
            specaxis        = 0,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.135,
            darkcurr        = 0.0,  # e-/pixel/hour
            saturation      = 65535.,
            nonlinear       = 0.86,
            mincounts       = -1e10,
            numamplifiers   = 2,
            gain            = np.atleast_1d([1.55, 1.56]),
            ronoise         = np.atleast_1d([3.9, 4.2]),
            )
        # Detector 2
        detector_dict2 = detector_dict1.copy()
        detector_dict2.update(dict(
            det=2,
            dataext=2,
            gain=np.atleast_1d([1.63, 1.70]),
            ronoise=np.atleast_1d([3.6, 3.6])
        ))

        # Instantiate
        detector_dicts = [detector_dict1, detector_dict2]
        detector = detector_container.DetectorContainer(**detector_dicts[det-1])

        if hdu is None:
            return detector

        # TODO: I don't know how to handle the hack below for the auto-generated
        # detector table...

        # Deal with number of amps
        namps = hdu[0].header['NUMAMPS']
        # The website does not give values for single amp per detector so we take the mean
        #   of the values provided
        if namps == 2 or (namps==4 and len(hdu)==3):  # Longslit readout mode is the latter.  This is a hack..
            detector.numamplifiers = 1
            detector.gain = np.atleast_1d(np.mean(detector.gain))
            detector.ronoise = np.atleast_1d(np.mean(detector.ronoise))
        elif namps == 4:
            pass
        else:
            raise PypeItError("Did not see this namps coming..")

        # Return
        return detector

    def check_spectrograph(self, filename):
        """
        Check that the selected spectrograph is the correct one for the input data.

        Args:
            filename (:obj:`str`): File to use when determining if the input spectrograph is the correct one.

        """

        super().check_spectrograph(filename)

        # check that we are using the right spectrograph (keck_lris_blue or keck_lris_blue_orig)
        _dateobs = Time(self.get_meta_value(filename, 'dateobs'), format='iso')
        # last day of keck_lris_blue_orig
        date_orig = Time('2009-04-30', format='iso')
        if _dateobs <= date_orig and self.name in ['keck_lris_blue']:
            raise PypeItError('This is not the correct spectrograph. Use keck_lris_blue_orig instead.')
        elif _dateobs > date_orig and self.name in ['keck_lris_blue_orig']:
            raise PypeItError('This is not the correct spectrograph. Use keck_lris_blue instead.')

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.
        
        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        par['calibrations']['slitedges']['det_min_spec_length'] = 0.1
        par['calibrations']['slitedges']['fit_min_spec_length'] = 0.2

        # 1D wavelength solution
        par['calibrations']['wavelengths']['rms_thresh_frac_fwhm'] = 0.06

        # Allow for longer exposure times on blue side (especially if using the Dome lamps)
        par['calibrations']['pixelflatframe']['exprng'] = [None, 300]
        par['calibrations']['traceframe']['exprng'] = [None, 300]
        par['calibrations']['illumflatframe']['exprng'] = [None, 300]

        par['calibrations']['standardframe']['exprng'] = [1, 901]

        return par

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

        # Adjust parameters based on settings used
        grating = self.get_meta_value(inp, 'dispname')

        # Wavelength calibrations
        match grating:
            case '300/5000':
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_blue_B300_5000_d680_ArCdHgKrNeXeZnFeAr.fits'
                par['calibrations']['wavelengths']['n_final'] = 2
                par['flexure']['spectrum'] = 'sky_LRISb_400.fits'
            case '400/3400':
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_blue_B400_3400_d560_ArCdHgNeZnFeAr.fits'
                par['calibrations']['wavelengths']['n_final'] = 2
                par['flexure']['spectrum'] = 'sky_LRISb_400.fits'
            case '600/4000':
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_blue_B600_4000_d560_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['sigdetect'] = 20.
                par['calibrations']['wavelengths']['n_final'] = 6
                par['flexure']['spectrum'] = 'sky_LRISb_600.fits'
            case '1200/3400':
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_blue_B1200_3400_d560_ArCdHgNeZn.fits'
                par['flexure']['spectrum'] = 'sky_LRISb_600.fits'

        # Slit tracing
        # Reduce the slit parameters because the flux does not span the full detector
        #   It is primarily on the upper half of the detector (usually)
        if grating == '300/5000':
            par['calibrations']['slitedges']['smash_range'] = [0.5, 1.]

        # Return
        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        super().init_meta()
        # Add the name of the dispersing element
        self.meta['dispname'] = dict(ext=0, card='GRISNAME')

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
        return ['GRISNAME', 'DICHNAME', 'SLITNAME']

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
                Processed bias frame used to identify bad pixels

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  All values are set to
            0.
        """
        # Call the base-class method to generate the empty bpm
        bpm_img = super().bpm(filename, det, shape=shape, msbias=msbias)

        # Only defined for det=1
        if det == 1:
            log.info("Using hard-coded BPM for det=1 on LRISb")
            bpm_img[:,:3] = 1

        return bpm_img

    # ------------------------------------------------------------------
    # Quicklook viewer (pypeit_qlview) hooks
    #
    # Untested!  LRIS Blue is not offered in the quicklook viewer.
    # ------------------------------------------------------------------

    qlview_label = 'LRIS Blue'

    def qlview_raw_columns(self):
        """
        Instrument-specific raw-file columns for the quicklook viewer; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_raw_columns`.
        """
        return [('Frame No', 'FRAMENO'), ('Object', 'OBJECT'), ('Img Type', 'IMTYPE'),
                ('Slit/Mask', 'MASKNAME'), ('Grism', 'GRISNAME'),
                ('Dichroic', 'DICHNAME'), ('Exp Time', 'EXPTIME')]

    def qlview_raw_info(self, hdr):
        """
        Read the quicklook-viewer raw-file column values; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_raw_info`.
        """
        info = koa_qlview_header_fields(hdr)
        info['OBJECT'] = hdr.get('TARGNAME', 'N/A')
        info['MASKNAME'] = hdr.get('SLITNAME', 'N/A')
        info['GRISNAME'] = hdr.get('GRISNAME', 'N/A')
        info['DICHNAME'] = hdr.get('DICHNAME', 'N/A')
        return info

    def qlview_reduced_columns(self):
        """
        Instrument-specific reduced-file columns for the quicklook viewer; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_reduced_columns`.
        """
        return [('Slit/Mask', 'decker'), ('Grating/Grism', 'dispname'),
                ('Dichroic', 'dichroic')]

    def qlview_reduced_info(self, hdr):
        """
        Read the quicklook-viewer reduced-file column values; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_reduced_info`.
        """
        return {
            'decker': hdr.get('SLITNAME', 'N/A'),
            'dispname': hdr.get('GRISNAME', 'N/A'),
            'dichroic': hdr.get('DICHNAME', 'N/A'),
        }


class KeckLRISBOrigSpectrograph(KeckLRISBSpectrograph):
    """
    Child to handle the LRISb detector packed prior to 01 JUL 2009
    """
    ndet = 2
    name = 'keck_lris_blue_orig'
    camera = 'LRISb'
    supported = True    # TODO: Is this true?
    comment = 'Blue camera; Original FITS file format; used until April 2009; see :doc:`lris`'

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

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
        detpar = super().get_detector_par(det, hdu=hdu)
        detpar['specflip'] = True
        return detpar

    def get_rawimage(self, raw_file, det):
        """
        Read raw images and generate a few other bits and pieces
        that are key for image processing.

        Over-ride standard get_rawimage() for LRISb to deal
        with the original approach

        Parameters
        ----------
        raw_file : :obj:`str`
            File to read
        det : :obj:`int`
            1-indexed detector to read

        Returns
        -------
        detector_par : :class:`pypeit.images.detector_container.DetectorContainer`
            Detector metadata parameters.
        raw_img : `numpy.ndarray`_
            Raw image for this detector.
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file
        exptime : :obj:`float`
            Exposure time read from the file header
        rawdatasec_img : `numpy.ndarray`_
            Data (Science) section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        oscansec_img : `numpy.ndarray`_
            Overscan section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        """
        # Image info
        image, hdul, elaptime, rawdatasec_img, oscansec_img = get_orig_rawimage(raw_file)
        # Cut down
        if np.max(rawdatasec_img) != 4:
            raise PypeItError("Deal with not 2 AMP mode!!")
        if det == 1:
            bad_amp = rawdatasec_img > 2
            rawdatasec_img[bad_amp] = 0
            bad_amp = oscansec_img > 2
            oscansec_img[bad_amp] = 0
        elif det == 2:
            # Kludge this to be 1 and 2's
            for timage in [rawdatasec_img, oscansec_img]:
                # Zero out
                bad_amp = timage <= 2
                timage[bad_amp] = 0
                # Offset
                good_amp = timage > 2
                timage[good_amp] -= 2
        else:
            raise PypeItError("Should not be here in keck_lris!")

        # Detector
        detector_par = self.get_detector_par(det, hdu=hdul)

#        # Flip the spectral axis
#        detector_par['specflip'] = True

        # Return
        return detector_par, image, hdul, elaptime, rawdatasec_img, oscansec_img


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
                always ignored.**

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  This is the mask of
            :class:`KeckLRISBSpectrograph`, which masks the first 3 columns
            of detector 1; all other values are set to 0.
        """
        # Call the base-class method, without the bias frame
        return super().bpm(filename, det, shape=shape, msbias=None)


class KeckLRISRSpectrograph(KeckLRISSpectrograph):
    """
    Child to handle Keck/LRISr specific code
    """
    name = 'keck_lris_red'
    camera = 'LRISr'
    header_name = 'LRIS'
    supported = True
    ql_supported = True
    comment = 'Red camera; Current FITS file format; ' \
              'LBNL detector, 2kx4k; used from May 2009, see :doc:`lris`'
    
    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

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
        # Binning
        # TODO: Could this be detector dependent??
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')

        # Detector 1
        detector_dict1 = dict(
            binning=binning,
            det=1,
            dataext=1,
            specaxis=0,
            specflip=False,
            spatflip=False,
            platescale=0.135,  # confirmed from keck website at: https://www2.keck.hawaii.edu/inst/lris/lris-red-upgrade-notes.html#dewar3
            darkcurr=0.0,  # e-/pixel/hour
            saturation=65535.,
            nonlinear=0.76,
            mincounts=-1e10,
            numamplifiers=2,
            gain=np.atleast_1d([1.255, 1.18]),
            ronoise=np.atleast_1d([4.64, 4.76]),
        )
        # Detector 2
        detector_dict2 = detector_dict1.copy()
        detector_dict2.update(dict(
            det=2,
            dataext=2,
            gain=np.atleast_1d([1.191, 1.162]),
            ronoise=np.atleast_1d([4.54, 4.62])
        ))

        if hdu is not None:
            # Allow for post COVID detector issues
            t2020_1 = Time("2020-06-30", format='isot')  # First run
            t2020_2 = Time("2020-07-29", format='isot')  # Second run
            # Check for the new detector (Mark4) upgrade
            t2021_upgrade = Time("2021-04-22", format='isot')
            date = Time(self.get_meta_value(self.get_headarr(hdu), 'mjd'), 
                             format='mjd')

            if date < t2020_1:
                pass
            elif date < t2020_2: # This is for the June 30 2020 run
                log.warning("We are using LRISr gain/RN values based on WMKO estimates.")
                detector_dict1['gain'] = np.atleast_1d([37.6])
                detector_dict2['gain'] = np.atleast_1d([1.26])
                detector_dict1['ronoise'] = np.atleast_1d([99.])
                detector_dict2['ronoise'] = np.atleast_1d([5.2])
            elif date >= t2021_upgrade:
                # Note:  We are unlikely to trip this.  Other things probably failed first
                raise PypeItError("This is the new detector.  Use keck_lris_red_mark4")
            else: # This is the 2020 July 29 run
                log.warning("We are using LRISr gain/RN values based on WMKO estimates.")
                detector_dict1['gain'] = np.atleast_1d([1.45])
                detector_dict2['gain'] = np.atleast_1d([1.25])
                detector_dict1['ronoise'] = np.atleast_1d([4.47])
                detector_dict2['ronoise'] = np.atleast_1d([4.75])

        # Instantiate
        detector_dicts = [detector_dict1, detector_dict2]
        detector = detector_container.DetectorContainer(**detector_dicts[det-1])

        if hdu is None:
            return detector

        # Deal with number of amps
        namps = hdu[0].header['NUMAMPS']
        # The website does not give values for single amp per detector so we take the mean
        #   of the values provided
        if namps == 2 or (namps==4 and len(hdu)==3):  # Longslit readout mode is the latter.  This is a hack..
            detector.numamplifiers = 1
            # Long silt mode
            if hdu[0].header['AMPPSIZE'] == '[1:1024,1:4096]':
                idx = 0 if det==1 else 1  # Vid1 for det=1, Vid4 for det=2
                detector.gain = np.atleast_1d(detector.gain[idx])
                detector.ronoise = np.atleast_1d(detector.ronoise[idx])
            else:
                detector.gain = np.atleast_1d(np.mean(detector.gain))
                detector.ronoise = np.atleast_1d(np.mean(detector.ronoise))
        elif namps == 4:
            pass
        else:
            raise PypeItError("Did not see this namps coming..")

        # Return
        return detector

    def check_spectrograph(self, filename):
        """
        Check that the selected spectrograph is the correct one for the input data.

        Args:
            filename (:obj:`str`): File to use when determining if the input spectrograph is the correct one.

        """
        super().check_spectrograph(filename)

        # check that we are using the right spectrograph (keck_lris_red, keck_lris_red_orig, or keck_lris_red_mark4)
        _dateobs = Time(self.get_meta_value(filename, 'dateobs'), format='iso')
        # starting date for keck_lris_red_mark4
        date_mark4 = Time('2021-04-22', format='iso')
        # last day of keck_lris_red_orig
        date_orig = Time('2009-05-02', format='iso')
        if _dateobs <= date_orig and self.name in ['keck_lris_red_mark4', 'keck_lris_red']:
            raise PypeItError('This is not the correct spectrograph. Use keck_lris_red_orig instead.')
        elif _dateobs >= date_mark4 and self.name in ['keck_lris_red_orig', 'keck_lris_red']:
            raise PypeItError('This is not the correct spectrograph. Use keck_lris_red_mark4 instead.')
        elif date_orig < _dateobs < date_mark4 and self.name in ['keck_lris_red_orig', 'keck_lris_red_mark4']:
            raise PypeItError('This is not the correct spectrograph. Use keck_lris_red instead.')

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.
        
        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        par['calibrations']['slitedges']['edge_thresh'] = 20.

        # Tilts
        # These are the defaults
        par['calibrations']['tilts']['tracethresh'] = 25
        par['calibrations']['tilts']['spat_order'] = 4
        par['calibrations']['tilts']['spec_order'] = 7
        par['calibrations']['tilts']['maxdev2d'] = 1.0
        par['calibrations']['tilts']['maxdev_tracefit'] = 1.0
        par['calibrations']['tilts']['sigrej2d'] = 5.0

        #  Sky Subtraction
        par['reduce']['skysub']['bspline_spacing'] = 0.8

        # Defaults for anything other than 1,1 binning
        #  Rest config_specific_par below if binning is (1,1)
        par['scienceframe']['process']['sigclip'] = 5.
        par['scienceframe']['process']['objlim'] = 5.

        # Sensitivity function defaults
        par['sensfunc']['algorithm'] = 'IR'
        par['sensfunc']['polyorder'] = 9

        return par

    # NOTE: This function is used by the dev-suite
    def get_ql_calib_dir(self, file):
        """
        Returns calibration file directory for quicklook reductions.

        Args:
            file (str):
              Image file

        Returns:
            :obj:`str`: Quicklook calibrations directory

        """
        lris_grating = self.get_meta_value(file, 'dispname')
        lris_dichroic = self.get_meta_value(file, 'dichroic')
        setup_path = lris_grating.replace('/','_') + '_d' + lris_dichroic
        return str(Path(self.name) / setup_path)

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

        # Adjust parameters based on binning & grating used
        grating = self.get_meta_value(inp, 'dispname')
        binning = self.get_meta_value(inp, 'binning')

        # Lacosmic CR settings
        #   Grab the defaults for LRISr
        # Unbinned LRISr needs very aggressive LACosmics parameters for 1x1 binning
        if binning == '1,1':
            sigclip = 3.0
            objlim = 0.5
            par['scienceframe']['process']['sigclip'] = sigclip
            par['scienceframe']['process']['objlim'] = objlim

        # Wavelength calibrations
        match grating:
            case '150/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R150_7500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['n_first'] = 2
                par['calibrations']['wavelengths']['n_final'] = 2
            case '300/5000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R300_5000_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '400/8500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R400_8500_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
                # par['calibrations']['wavelengths']['sigdetect'] = 20.0
            case '600/5000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R600_5000_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '600/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R600_7500_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '600/10000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R600_10000_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '831/8200':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R831_8200_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['sigdetect'] = 30.0  # lots of ghost lines
            case '900/5500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R900_5500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['sigdetect'] = 30.0  # lots of ghost lines
            case '1200/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R1200_7500_ArCdHgKrNeXeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '1200/9000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_R1200_9000.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'

        # Return
        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the PypeIt-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        super().init_meta()
        # Add the name of the dispersing element
        self.meta['dispname'] = dict(ext=0, card='GRANAME')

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
        return super().configuration_keys() + ['dispangle', 'cenwave']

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
        return ['GRANAME', 'DICHNAME', 'SLITNAME', 'GRANGLE', 'WAVELEN', 'TAPLINES', 'NUMAMPS']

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
                Processed bias frame used to identify bad pixels.

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  All values are set to
            0.
        """
        # Call the base-class method to generate the empty bpm
        bpm_img = super().bpm(filename, det, shape=shape, msbias=msbias)

        # Only defined for det=2
        if det == 2:
            log.info("Using hard-coded BPM for det=2 on LRISr")

            # Get the binning
            hdu = io.fits_open(filename)
            binning = hdu[0].header['BINNING']
            hdu.close()

            # Apply the mask
            xbin = int(binning.split(',')[0])
            badc = 16//xbin
            bpm_img[:,:badc] = 1

            # Mask the end too (this is risky as an edge may appear)
            #  But there is often weird behavior at the ends of these detectors
            bpm_img[:,-10:] = 1

        return bpm_img

class KeckLRISRMark4Spectrograph(KeckLRISRSpectrograph):
    """
    Child to handle the new Mark4 detector
    """
    ndet = 1
    name = 'keck_lris_red_mark4'
    supported = True
    comment = 'Red camera; New Mark4 detector, in operation since May 2021; see :doc:`lris`'

    def init_meta(self):
        super().init_meta()
        # Over-ride a pair
        self.meta['mjd'] = dict(ext=0, card='MJD')
        self.meta['exptime'] = dict(ext=0, card='TELAPSE')
        self.meta['amp'] = dict(ext=0, card='TAPLINES')

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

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
        # Binning
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')

        # Detector 1
        detector_dict1 = dict(
            binning=binning,
            det=1,
            dataext=0,
            specaxis=0,
            specflip=True,  
            spatflip=True,
            platescale=0.135,  # From the web page
            darkcurr=0.0,  # e-/pixel/hour
            saturation=65535.,
            nonlinear=0.76,
            mincounts=-1e10,
            numamplifiers=2,  # These are defaults but can modify below
            gain=np.atleast_1d([1.61, 1.67*0.959]), # Assumes AMPMODE=HSPLIT,VUP;  Corrected by JXP using 2x1 binned flats
            ronoise=np.atleast_1d([3.65, 3.52]),
        )

        if hdu is None:
            return detector_container.DetectorContainer(**detector_dict1)

        # Date of Mark4 installation
        t2021_upgrade = Time("2021-04-22", format='isot')
        # TODO -- Update with the date we transitioned to the correct ones
        t_gdhead = Time("2029-01-01", format='isot')
        date = Time(hdu[0].header['MJD'], format='mjd')

        if date < t2021_upgrade:
            raise PypeItError("This is not the Mark4 detector.  Use a different keck_lris_red spectrograph")

        # Deal with the intermediate headers
        if date < t_gdhead:
            amp_mode = hdu[0].header['AMPMODE']
            log.info("AMPMODE = {:s}".format(amp_mode))
            # Load up translation dict
            ampmode_translate_file = dataPaths.spectrographs.get_file_path(
                    'keck_lris_red_mark4/dict_for_ampmode.json')
            # Force any possible pathlib.Path object to string before `loadjson`
            ampmode_translate_dict = utils.loadjson(str(ampmode_translate_file))
            # Load up the corrected header
            _amp = ampmode_translate_dict[amp_mode]
            swap_binning = f"{binning[-1]}_{binning[0]}" # LRIS convention is oppopsite ours
            header_file = dataPaths.spectrographs.get_file_path(
                    f'keck_lris_red_mark4/header{_amp}_{swap_binning}.fits')
            correct_header = fits.getheader(header_file)
        else:
            correct_header = hdu[0].header

        # Deal with number of amps
        detector_dict1['numamplifiers'] = correct_header['TAPLINES']

        # The website does not give values for single amp per detector so we take the mean
        #   of the values provided
        if detector_dict1['numamplifiers'] == 2: 
            pass
        elif detector_dict1['numamplifiers'] == 4:
            # From the web page on 2021-10-04 (L1, L2, U1, U2)
            #  Corrected by JXP and SS using chk_lris_mark4_gain.py in the DevSuite
            detector_dict1['gain'] = np.atleast_1d([1.710, 
                                                    1.64*1.0245,  # L2
                                                    1.61*1.0185,  # U1
                                                    1.67*1.0052]) # U2
            detector_dict1['ronoise'] = np.atleast_1d([3.64, 3.45, 3.65, 3.52])
        else:
            raise PypeItError("Did not see this namps coming..")

        detector_dict1['datasec'] = []
        detector_dict1['oscansec'] = []

        # Parse which AMPS were used
        used_amps = []
        for amp in range(4):
            if f'AMPNM{amp}' in correct_header.keys():
                used_amps.append(amp)
        # Check
        assert detector_dict1['numamplifiers'] == len(used_amps)

        # Reverse engenieering to translate LRIS DSEC, BSEC
        #  into ones friendly for PypeIt...
        binspec = int(binning[0])
        binspatial = int(binning[-1])
        
        for iamp in used_amps:
            # These are column, row
            dsecs = correct_header[f'DSEC{iamp}'].split(',')
            d_rows = [int(item) for item in dsecs[1][:-1].split(':')]
            d_cols = [int(item) for item in dsecs[0][1:].split(':')]
            bsecs = correct_header[f'BSEC{iamp}'].split(',')
            o_rows = [int(item) for item in bsecs[1][:-1].split(':')]
            o_cols = [int(item) for item in bsecs[0][1:].split(':')]

            # Deal with binning (heaven help me!!)
            d_rows = [str(item*binspec) if item != 1 else str(item) for item in d_rows]
            o_rows = [str(item*binspec) if item != 1 else str(item) for item in o_rows]
            d_cols = [str(item*binspatial) if item != 1 else str(item) for item in d_cols]
            o_cols = [str(item*binspatial) if item != 1 else str(item) for item in o_cols]

            # These are now row, column
            #  And they need to be native!!  i.e. no binning accounted for..
            detector_dict1['datasec'] += [f"[{':'.join(d_rows)},{':'.join(d_cols)}]"]
            detector_dict1['oscansec'] += [f"[{':'.join(o_rows)},{':'.join(o_cols)}]"]

        detector_dict1['datasec'] = np.array(detector_dict1['datasec'])
        detector_dict1['oscansec'] = np.array(detector_dict1['oscansec'])

        # Instantiate
        detector = detector_container.DetectorContainer(**detector_dict1)

        #print('Dict1:', detector_dict1)
        #print('Binning:', binning)

        # Return
        return detector

    def get_rawimage(self, raw_file, det):
        """
        Read raw images and generate a few other bits and pieces
        that are key for image processing.

        Over-ride standard get_rawimage() for LRIS

        Parameters
        ----------
        raw_file : :obj:`str`
            File to read
        det : :obj:`int`
            1-indexed detector to read

        Returns
        -------
        detector_par : :class:`pypeit.images.detector_container.DetectorContainer`
            Detector metadata parameters.
        raw_img : `numpy.ndarray`_
            Raw image for this detector.
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file
        exptime : :obj:`float`
            Exposure time read from the file header
        rawdatasec_img : `numpy.ndarray`_
            Data (Science) section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        oscansec_img : `numpy.ndarray`_
            Overscan section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        """
        # Note:  There is no way we know to super super super
        return spectrograph.Spectrograph.get_rawimage(self, raw_file, det)

    # ------------------------------------------------------------------
    # Quicklook viewer (pypeit_qlview) hooks
    # ------------------------------------------------------------------

    qlview_supported = True
    qlview_label = 'LRIS Red'

    def qlview_raw_columns(self):
        """
        Instrument-specific raw-file columns for the quicklook viewer; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_raw_columns`.
        """
        return [('Frame No', 'FRAMENO'), ('Object', 'OBJECT'), ('Img Type', 'IMTYPE'),
                ('Slit/Mask', 'MASKNAME'), ('Grating', 'GRANAME'),
                ('Grating Angle', 'GRANGLE'), ('Dichroic', 'DICHNAME'),
                ('Binning', 'BINNING'), ('Exp Time', 'EXPTIME')]

    def qlview_raw_info(self, hdr):
        """
        Read the quicklook-viewer raw-file column values; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_raw_info`.

        The object is the observer-entered ``OBJECT`` (e.g., "internal flat"),
        falling back to ``TARGNAME``.  The image type is not in the headers
        written at the telescope (``KOAIMTYP`` is only added by KOA), so it
        is inferred from the lamps and trapdoor; see
        :func:`_qlview_image_type`.
        """
        info = koa_qlview_header_fields(hdr)
        info['OBJECT'] = hdr.get('OBJECT', hdr.get('TARGNAME', 'N/A'))
        info['IMTYPE'] = self._qlview_image_type(hdr)
        info['MASKNAME'] = hdr.get('SLITNAME', 'N/A')
        info['GRANAME'] = hdr.get('GRANAME', 'N/A')
        info['GRANGLE'] = self._qlview_grating_angle(hdr)
        info['DICHNAME'] = hdr.get('DICHNAME', 'N/A')
        info['BINNING'] = hdr.get('BINNING', 'N/A')
        return info

    @staticmethod
    def _qlview_grating_angle(hdr):
        """
        Format the grating angle (``GRANGLE``) for the quicklook viewer.

        Args:
            hdr (`astropy.io.fits.Header`_):
                Primary header.

        Returns:
            :obj:`str`: The angle in degrees to two decimal places, the raw
            value if it is not a number, or ``N/A`` if it is missing.
        """
        grangle = hdr.get('GRANGLE', None)
        if grangle is None:
            return 'N/A'
        try:
            return f'{float(grangle):.2f}'
        except (TypeError, ValueError):
            return str(grangle)

    def _qlview_image_type(self, hdr):
        """
        Infer the type of a raw frame for display in the quicklook viewer.

        Uses the same lamp status (``lampstat01``) and trapdoor (``hatch``)
        criteria as :func:`check_frame_type`, but without the exposure-time
        limits, so it is a guide rather than PypeIt's frame typing.

        Args:
            hdr (`astropy.io.fits.Header`_):
                Primary header of a raw file.

        Returns:
            :obj:`str`: ``Arc``, ``Flat``, ``Bias``, ``Dark``, ``Science``, or
            ``N/A`` if the header lacks the needed keywords.
        """
        trapdoor = hdr.get('TRAPDOOR', None)
        try:
            lamps = self.compound_meta([hdr], 'lampstat01')
        except Exception:
            return 'N/A'
        if lamps == 'on' or lamps in ['Halogen', '2H']:
            return 'Flat'
        if lamps != 'off':
            return 'Arc'
        if trapdoor == 'open':
            return 'Science'
        if trapdoor == 'closed':
            return 'Bias' if not hdr.get('TTIME', 0) else 'Dark'
        return 'N/A'

    def qlview_reduced_columns(self):
        """
        Instrument-specific reduced-file columns for the quicklook viewer; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_reduced_columns`.
        """
        return [('Slit/Mask', 'decker'), ('Grating/Grism', 'dispname'),
                ('Grating Angle', 'dispangle'), ('Dichroic', 'dichroic'),
                ('Binning', 'binning')]

    def qlview_reduced_info(self, hdr):
        """
        Read the quicklook-viewer reduced-file column values; see
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.qlview_reduced_info`.
        """
        return {
            'decker': hdr.get('SLITNAME', 'N/A'),
            'dispname': hdr.get('GRANAME', 'N/A'),
            'dispangle': self._qlview_grating_angle(hdr),
            'dichroic': hdr.get('DICHNAME', 'N/A'),
            'binning': hdr.get('BINNING', 'N/A'),
        }

class KeckLRISROrigSpectrograph(KeckLRISRSpectrograph):
    """
    Child to handle the original LRISr detector (up to 2009-05-02)
    """
    ndet = 1
    name = 'keck_lris_red_orig'
    camera = 'LRISr'
    supported = True
    comment = 'Red camera; Original FITS file format; used until April 2009; see :doc:`lris`'

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.
        
        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        return par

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

        # Adjust parameters based on grating used
        grating = self.get_meta_value(inp, 'dispname')

        # Wavelength calibrations
        match grating:
            case '150/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R150_7500_ArHgNe.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
                par['calibrations']['wavelengths']['n_first'] = 2
                par['calibrations']['wavelengths']['n_final'] = 2
            case '300/5000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R300_5000_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '400/8500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R400_8500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '600/5000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R600_5000_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '600/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R600_7500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '600/10000':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R600_10000_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '831/8200':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R831_8200_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '900/5500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R900_5500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'
            case '1200/7500':
                par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_lris_red_orig_R1200_7500_ArCdHgNeZn.fits'
                par['calibrations']['wavelengths']['method'] = 'full_template'

        # Return
        return par

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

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
        # Binning
        # TODO: Could this be detector dependent??
        binning = '1,1' if hdu is None else self.get_meta_value(self.get_headarr(hdu), 'binning')

        # Detector 1
        detector_dict1 = dict(
            binning=binning,
            det=1,
            dataext=1,
            specaxis=1,
            specflip=False,
            spatflip=False,
            platescale=0.211,  # confirmed from keck website at: https://www2.keck.hawaii.edu/inst/lris/lris-red-upgrade-notes.html#dewar3
            darkcurr=0.0,  # e-/pixel/hour
            saturation=65535.,
            nonlinear=0.76,
            mincounts=-1e10,
            numamplifiers=2,
            gain=np.atleast_1d([1.98, 2.17]),    # TAKEN FROM LOWREDUX
            ronoise=np.atleast_1d([6.1, 6.3]),   # TAKEN FROM LOWREDUX
        )
        # Instantiate
        detector = detector_container.DetectorContainer(**detector_dict1)

        # Deal with number of amps
        if hdu is not None and hdu[0].header['NUMAMPS'] != 2:
            raise PypeItError("Did not see this namps coming..")

        # Return
        return detector

    def get_rawimage(self, raw_file, det):
        """
        Read raw images and generate a few other bits and pieces
        that are key for image processing.

        Over-ride standard get_rawimage() for LRIS

        Parameters
        ----------
        raw_file : :obj:`str`
            File to read
        det : :obj:`int`
            1-indexed detector to read

        Returns
        -------
        detector_par : :class:`pypeit.images.detector_container.DetectorContainer`
            Detector metadata parameters.
        raw_img : `numpy.ndarray`_
            Raw image for this detector.
        hdu : `astropy.io.fits.HDUList`_
            Opened fits file
        exptime : :obj:`float`
            Exposure time read from the file header
        rawdatasec_img : `numpy.ndarray`_
            Data (Science) section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        oscansec_img : `numpy.ndarray`_
            Overscan section of the detector as provided by setting the
            (1-indexed) number of the amplifier used to read each detector
            pixel. Pixels unassociated with any amplifier are set to 0.
        """
        # Image info
        image, hdul, elaptime, rawdatasec_img, oscansec_img = get_orig_rawimage(raw_file)
        # Detector
        detector_par = self.get_detector_par(det, hdu=hdul)
        # Return
        return detector_par, image, hdul, elaptime, rawdatasec_img, oscansec_img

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
                always ignored.**

        Returns:
            `numpy.ndarray`_: An integer array with a masked value set
            to 1 and an unmasked value set to 0.  This is the mask of
            :class:`KeckLRISRSpectrograph`, which masks the first
            ``16//xbin`` and the last 10 columns of detector 2, where
            ``xbin`` is read from the ``BINNING`` card of ``filename``; all
            other values are set to 0.
        """
        # Call the base-class method, without the bias frame
        return super().bpm(filename, det, shape=shape, msbias=None)


def lris_read_amp(inp, ext):
    """
    Read one amplifier of an LRIS multi-extension FITS image

    Args:
        inp (str, astropy.io.fits.HDUList):
            filename or HDUList
        ext (int):
            Extension index

    Returns:
        tuple:
            data
            predata
            postdata
            x1
            y1

    """
    # Parse input
    if isinstance(inp, str):
        hdu = io.fits_open(inp)
    else:
        hdu = inp
    # Count the number of extensions
    n_ext = np.sum(['VidInp' in h.name for h in hdu])

    # Get the pre and post pix values
    # for LRIS red POSTLINE = 20, POSTPIX = 80, PRELINE = 0, PRECOL = 12
    head0 = hdu[0].header
    precol = head0['precol']
    postpix = head0['postpix']

    # Deal with binning
    binning = head0['BINNING']
    xbin, ybin = [int(ibin) for ibin in binning.split(',')]
    precol = precol//xbin
    postpix = postpix//xbin

    # get entire extension...
    temp = hdu[ext].data.transpose() # Silly Python nrow,ncol formatting
    tsize = temp.shape
    nxt = tsize[0]

    # parse the DETSEC keyword to determine the size of the array.
    header = hdu[ext].header
    detsec = header['DETSEC']
    x1, x2, y1, y2 = np.array(parse.load_sections(detsec, fmt_iraf=False)).flatten()

    # parse the DATASEC keyword to determine the size of the science region (unbinned)
    datasec = header['DATASEC']
    xdata1, xdata2, ydata1, ydata2 = np.array(parse.load_sections(datasec, fmt_iraf=False)).flatten()
    # grab the components...
    predata = temp[0:precol, :]
    # datasec appears to have the x value for the keywords that are zero
    # based. This is only true in the image header extensions
    # not true in the main header.  They also appear inconsistent between
    # LRISr and LRISb!
    #data     = temp[xdata1-1:xdata2-1,*]
    #data = temp[xdata1:xdata2+1, :]
    if (xdata1-1) != precol:
        raise PypeItError("Something wrong in LRIS datasec or precol")
    xshape = 1024 // xbin * (4//n_ext)  # Allow for single amp
    if (xshape+precol+postpix) != temp.shape[0]:
        log.warning("Unexpected size for LRIS detector.  We expect you did some windowing...")
        xshape = temp.shape[0] - precol - postpix
    data = temp[precol:precol+xshape,:]
    postdata = temp[nxt-postpix:nxt, :]

    # flip in X as needed...
    if x1 > x2:
        xt = x2
        x2 = x1
        x1 = xt
        data = np.flipud(data)

    # flip in Y as needed...
    if y1 > y2:
        yt = y2
        y2 = y1
        y1 = yt
        data = np.fliplr(data)
        predata = np.fliplr(predata)
        postdata = np.fliplr(postdata)

    return data, predata, postdata, x1, y1


def convert_lowredux_pixelflat(infil, outfil, specflip=False, separate_extensions=False):
    """ Convert LowRedux pixelflat to PYPIT format
    Returns
    -------

    """
    # Read
    hdu0 = io.fits_open(infil)
    data = hdu0[0].data

    #
    prihdu = fits.PrimaryHDU()
    hdus = [prihdu]
    prihdu.header['CALIBTYP'] = ('Flat', 'PypeIt: Calibration frame type')

    # Detector 1
    if separate_extensions:
        img1 = hdu0['DET1'].data
    else:
        img1 = data[:, :data.shape[1] // 2]
    if specflip:
        img1 = np.flip(img1, axis=0)
    hdu = fits.ImageHDU(img1)
    hdu.name = 'DET01-PIXELFLAT_NORM'
    prihdu.header['EXT0001'] = hdu.name
    hdus.append(hdu)

    # Detector 2
    if separate_extensions:
        img2 = hdu0['DET2'].data
    else:
        img2 = data[:, data.shape[1] // 2:]
    if specflip:
        img2 = np.flip(img2, axis=0)
    hdu = fits.ImageHDU(img2)
    hdu.name = 'DET02-PIXELFLAT_NORM'
    prihdu.header['EXT0002'] = hdu.name
    hdus.append(hdu)

    # Finish
    hdulist = fits.HDUList(hdus)
    hdulist.writeto(outfil, overwrite=True)
    print('Wrote {:s}'.format(outfil))


def get_orig_rawimage(raw_file, debug=False):
    """
    Read a raw, original LRIS data frame.

    Ported from LOWREDUX long_oscan.pro lris_oscan()

    Parameters
    ----------
    raw_file : :obj:`str`
        Filename
    debug : :obj:`bool`, optional
        Run in debug mode (doesn't do anything)

    Returns
    -------
    raw_img : `numpy.ndarray`_
        Raw image for this detector.
    hdu : `astropy.io.fits.HDUList`_
        Opened fits file
    exptime : :obj:`float`
        Exposure time read from the file header
    rawdatasec_img : `numpy.ndarray`_
        Data (Science) section of the detector as provided by setting the
        (1-indexed) number of the amplifier used to read each detector pixel.
        Pixels unassociated with any amplifier are set to 0.
    oscansec_img : `numpy.ndarray`_
        Overscan section of the detector as provided by setting the
        (1-indexed) number of the amplifier used to read each detector pixel.
        Pixels unassociated with any amplifier are set to 0.
    """
    # Open
    hdul = io.fits_open(raw_file)
    head0 = hdul[0].header
    # TODO -- Check date here and error/warn if not after the upgrade
    image = hdul[0].data.astype(float)

    # Get post, pre-pix values
    postpix = head0['POSTPIX']
    prepix = head0['PREPIX']
    post_buffer1 = 4
    post_buffer2 = 8
    namps = head0['NUMAMPS']

    # get the x and y binning factors...
    binning = head0['BINNING']
    xbin, ybin = [int(ibin) for ibin in binning.split(',')]

    rawdatasec_img = np.zeros_like(image, dtype=int)
    oscansec_img = np.zeros_like(image, dtype=int)

    datacol = namps * (prepix // xbin) + np.arange(namps) * 1024 // xbin
    postcol = datacol[namps - 1] + (1024 + post_buffer1) // xbin
    for iamp in range(namps): #= 0, namps - 1L
        biascols = np.arange((postpix - post_buffer2) // xbin) + (
                iamp * postpix) // xbin + postcol
        oscansec_img[:, biascols] = iamp+1
        imagecols = np.arange(1024 // xbin) + iamp * 1024 // xbin
        rawdatasec_img[:,imagecols + namps*(prepix // xbin)] = iamp+1
    return image, hdul, float(head0['ELAPTIME']), \
           rawdatasec_img, oscansec_img


