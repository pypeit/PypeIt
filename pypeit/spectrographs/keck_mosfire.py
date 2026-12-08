"""
Module for Keck/MOSFIRE specific methods.

.. include:: ../include/links.rst
"""
import copy
from pathlib import Path

import numpy as np

from astropy.io import fits
from astropy.table import Table

from pypeit import log
from pypeit import PypeItError
from pypeit import telescopes
from pypeit.core import framematch, meta
from pypeit import utils
from pypeit import io
from pypeit.spectrographs import spectrograph
from pypeit.images import detector_container
from pypeit.par import parset
from pypeit.spectrographs.slitmask import SlitMask

from IPython import embed


MOSFIRE_READ_NOISE = {1: 21.0, 4: 10.8, 8: 7.7, 16: 5.8, 32: 4.2, 64: 3.5, 128: 3.0}
"""
MOSFIRE read noise in e- rms per frame, keyed by the number of reads per
group (``NUMREADS``): 1 is CDS (``SAMPMODE = 2``), the others MCDS-N
(``SAMPMODE = 3``).  From the Keck MOSFIRE detector page,
https://www2.keck.hawaii.edu/inst/mosfire/detector.html.
"""

MOSFIRE_DEFAULT_READ_NOISE = MOSFIRE_READ_NOISE[16]
"""Read noise [e-] used without a header: MCDS-16, the default readout mode."""


def mosfire_read_noise(sampmode, numreads):
    """
    Read noise for a MOSFIRE readout mode.

    The value is interpolated linearly in ``log2(N)`` between the
    entries of :data:`MOSFIRE_READ_NOISE` and held at the end values outside
    them.  CDS (``SAMPMODE = 2``) is ``N = 1`` whatever ``NUMREADS``
    says.

    Args:
        sampmode (:obj:`int`):
            Header ``SAMPMODE``: 1 Single, 2 CDS, 3 MCDS, 4 UTR.
        numreads (:obj:`int`):
            Header ``NUMREADS``, the number of reads per group.

    Returns:
        :obj:`float`: Read noise in e- rms, or None if the mode is not CDS
        or MCDS with a positive number of reads (Single, UTR and missing
        cards are not tabulated).
    """
    try:
        sampmode = int(sampmode)
        nreads = 1 if sampmode == 2 else int(numreads)
    except (TypeError, ValueError):
        return None
    if sampmode not in (2, 3) or nreads < 1:
        return None
    n = np.array(sorted(MOSFIRE_READ_NOISE))
    rn = np.array([MOSFIRE_READ_NOISE[k] for k in n])
    return float(np.interp(np.log2(nreads), np.log2(n), rn))


def read_slit_list(hdu, extname):
    """
    Read a MOSFIRE slit-list extension (``Science_Slit_List``,
    ``Mechanical_Slit_List`` or ``Alignment_Slit_List``) as a
    :class:`~astropy.table.Table` of stripped strings, one column per
    ``TTYPE``.

    The extensions are FITS ASCII tables. In some KOA frames (e.g. MOSFIRE
    2016-01-06, every frame of the night) the table bytes sit one 80-character
    card further into the data block than the header says: the parsed columns
    are then shifted garbage (blank or truncated slit numbers) and the last row
    hides in the block padding. When the parsed ``Slit_Number`` and
    ``Slit_width`` columns do not read as integers and floats (or blanks), the
    rows are re-read from the raw data block, padding included, at the byte
    shift at which the most rows parse. The astropy parse is returned
    unchanged when it is consistent, or when the raw block cannot be read (an
    in-memory HDU list).

    Args:
        hdu (`astropy.io.fits.HDUList`_): Open file.
        extname (:obj:`str`): Extension name.

    Returns:
        `astropy.table.Table`_: Stripped strings; empty when the extension is
        missing.
    """
    try:
        tab = hdu[extname]
    except KeyError:
        return Table()
    hdr = tab.header
    names = [hdr[f'TTYPE{i}'] for i in range(1, hdr['TFIELDS'] + 1)]
    if not isinstance(tab, fits.TableHDU):
        # a binary table (not what MOSFIRE writes, but what a test may build): no byte layout to re-read
        return Table([[str(v).strip() for v in tab.data[n]] for n in names], names=names, dtype=[str] * len(names))
    spans = [(hdr[f'TBCOL{i}'] - 1, int(hdr[f'TFORM{i}'].strip()[1:])) for i in range(1, hdr['TFIELDS'] + 1)]
    n1, n2 = hdr['NAXIS1'], hdr['NAXIS2']

    def rows_at(raw, shift):
        out = []
        for r in range(n2):
            line = raw[shift + r * n1:shift + (r + 1) * n1]
            if len(line) < n1:
                return None
            out.append([line[a:a + w].decode('ascii', 'replace').strip() for a, w in spans])
        return out

    def score(rows):
        """(rows that parse: integer number and float width, characters read), or (-1, 0) when a row is
        inconsistent. The characters break ties between neighbouring shifts that truncate a field ('2' for '20')."""
        if rows is None:
            return (-1, 0)
        n = 0
        for r in rows:
            num = r[names.index('Slit_Number')] if 'Slit_Number' in names else ''
            wid = r[names.index('Slit_width')] if 'Slit_width' in names else ''
            if num and not num.isdigit():
                return (-1, 0)
            try:
                if wid:
                    float(wid)
            except ValueError:
                return (-1, 0)
            n += bool(num) and bool(wid)
        return (n, sum(len(c) for r in rows for c in r))

    raw = tab.data.tobytes()
    rows = rows_at(raw, 0)
    best = score(rows)
    if best[0] <= 0 and getattr(tab, '_file', None) is not None:
        block = tab._get_raw_data(tab._data_size, 'ubyte', tab._data_offset)
        if block is not None:
            block = bytes(block)
            found = None
            for shift in range(1, len(block) - n1 * n2 + 1):
                cand = rows_at(block, shift)
                sc = score(cand)
                if sc > best:
                    best, rows, found = sc, cand, shift
            if found:
                log.warning(f'{extname} of {hdu.filename()} is shifted by {found} bytes in its data block; '
                            f'{best[0]} rows re-read from the raw block.')
    rows = rows or []
    return Table(rows=rows, names=names, dtype=[str] * len(names)) if rows \
        else Table(names=names, dtype=[str] * len(names))


class KeckMOSFIRESpectrograph(spectrograph.Spectrograph):
    """
    Child to handle Keck/MOSFIRE specific code
    """
    ndet = 1
    name = 'keck_mosfire'
    telescope = telescopes.KeckTelescopePar()
    camera = 'MOSFIRE'
    url = 'https://www2.keck.hawaii.edu/inst/mosfire/home.html'
    header_name = 'MOSFIRE'
    supported = True
    comment = 'Gratings tested: Y, J, J2, H, K; see :doc:`mosfire`'

    def get_detector_par(self, det, hdu=None):
        """
        Return metadata for the selected detector.

        Args:
            det (:obj:`int`):
                1-indexed detector number.
            hdu (`astropy.io.fits.HDUList`_, optional):
                The open fits file with the raw image of interest.  If not
                provided, frame-dependent parameters are set to a default.
                The read noise follows the readout mode in the ``SAMPMODE``
                and ``NUMREADS`` cards (see :func:`mosfire_read_noise`);
                without a header it is the MCDS-16 value.

        Returns:
            :class:`~pypeit.images.detector_container.DetectorContainer`:
            Object with the detector metadata.
        """
        ronoise = MOSFIRE_DEFAULT_READ_NOISE
        if hdu is not None:
            sampmode, numreads = hdu[0].header.get('SAMPMODE'), hdu[0].header.get('NUMREADS')
            _ronoise = mosfire_read_noise(sampmode, numreads)
            if _ronoise is None:
                log.warning(f'No tabulated read noise for SAMPMODE={sampmode}, NUMREADS={numreads}; '
                            f'using {ronoise} e- (MCDS-16).')
            else:
                ronoise = _ronoise

        # Detector 1
        detector_dict = dict(
            binning         = '1,1',
            det             = 1,
            dataext         = 0,
            specaxis        = 1,
            specflip        = False,
            spatflip        = False,
            platescale      = 0.1798,
            darkcurr        = 28.8,  # e-/pixel/hour  (=0.008 e-/pixel/s)
            saturation      = 1e9, # ADU, this is hacked for now
            nonlinear       = 1.00,  # docs say linear to 90,000 but our flats are usually higher
            numamplifiers   = 1,
            mincounts       = -1e10,
            gain            = np.atleast_1d(2.15),  # Taken from MOSFIRE detector webpage
            ronoise         = np.atleast_1d(ronoise),  # from SAMPMODE/NUMREADS; MCDS-16 by default
            datasec         = np.atleast_1d('[5:2044,5:2044]'),
            #oscansec        = np.atleast_1d('[:,:]')
        )
        return detector_container.DetectorContainer(**detector_dict)

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        # Wavelengths
        # 1D wavelength solution
        par['calibrations']['wavelengths']['rms_thresh_frac_fwhm'] = 0.11 #0.20  # Might be grating dependent..
        par['calibrations']['wavelengths']['sigdetect']=5.0
        par['calibrations']['wavelengths']['fwhm']= 5.0
        par['calibrations']['wavelengths']['n_final']= 4
        par['calibrations']['wavelengths']['lamps'] = ['OH_NIRES']
        #par['calibrations']['wavelengths']['nonlinear_counts'] = self.detector[0]['nonlinear'] * self.detector[0]['saturation']
        par['calibrations']['wavelengths']['method'] = 'holy-grail'
        # Reidentification parameters
        #par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_nires.fits'
        par['calibrations']['slitedges']['edge_thresh'] = 50.
        par['calibrations']['slitedges']['sync_predict'] = 'nearest'

        # Flats
        # Do not illumination correct. We should also not be flat fielding given the bars.
        # TODO Implement imaging flats for MOSFIRE. Do test with/without illumination flats.
        # Turn of illumflat
        turn_off = dict(use_biasimage=False, use_overscan=False, use_darkimage=False)
        par.reset_all_processimages_par(**turn_off)

        # Extraction
        par['reduce']['skysub']['bspline_spacing'] = 0.8
        par['reduce']['extraction']['sn_gauss'] = 4.0
        # Keep the object-finding trace during local sky subtraction and
        # extraction.  With the trace refinement on, the nodded J2 frame
        # m220409_0037 (dev-suite J2_long) walks 1.3 px (up to 2.6 px) off the
        # star -- next to the negative trace of its background frame --, the
        # outlier rejection then masks ~4000 on-trace pixels, and the extracted
        # flux is 16-28% low; which way it goes depends on 1e-6-level input
        # differences.  With the object-finding trace the extraction is stable
        # and agrees with the other nod frames.
        par['reduce']['extraction']['refine_trace'] = False

        # Flexure
        par['flexure']['spec_method'] = 'skip'

        par['scienceframe']['process']['sigclip'] = 20.0
        par['scienceframe']['process']['satpix'] ='nothing'

        # Set the default exposure time ranges for the frame typing
        par['calibrations']['standardframe']['exprng'] = [None, 20]
        par['calibrations']['arcframe']['exprng'] = [1, None]
        par['calibrations']['darkframe']['exprng'] = [1, None]
        par['scienceframe']['exprng'] = [20, None]

        # Sensitivity function parameters
        par['sensfunc']['extrap_blu'] = 0.0  # Y-band contaminated by higher order so don't extrap much
        par['sensfunc']['extrap_red'] = 0.0
        par['fluxcalib']['extrap_sens'] = True
        par['sensfunc']['algorithm'] = 'IR'
        par['sensfunc']['polyorder'] = 13
        par['sensfunc']['IR']['maxiter'] = 2
        par['sensfunc']['IR']['telgridfile'] = 'TellPCA_3000_26000_R10000.fits'
        return par

    # NOTE: This function is used by the dev-suite
    def get_ql_calib_dir(self, file):
        """
        Returns calibrations file directory for quicklook reductions.

        Args:
            file (str):
              Image file

        Returns:
            :obj:`str`: Quicklook calibrations directory

        """
        mosfire_filter = self.get_meta_value(file, 'filter1')
        return str(Path(self.name) / mosfire_filter)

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

        # Adjust parameters based on decker, filter, and slitrange used
        decker = self.get_meta_value(inp, 'decker')
        filter = self.get_meta_value(inp, 'filter1')
        slitrange = self.get_meta_value(inp, 'slitrange')
        pix_start, pix_end = slitrange.split(':')

        if 'LONGSLIT' in decker:
            # turn PCA off
            par['calibrations']['slitedges']['sync_predict'] = 'nearest'
            # if "x" is not in the maskname, the maskname does not include the number of CSU
            # used for the longslit and the length of the longslit cannot be determined
            if ('LONGSLIT-46x' not in decker) and ('x' in decker):
                # exclude the random slits outside the longslit from slit tracing
                par['calibrations']['slitedges']['exclude_regions'] = (
                    [f'1:0:{pix_start}', f'1:{pix_end}:2040']
                )
                par['calibrations']['slitedges']['det_buffer'] = 0
                # artificially add left and right edges
                par['calibrations']['slitedges']['bound_detector'] = True
            # set offsets for coadd2d
            par['coadd2d']['offsets'] = 'header'

        # Turn on the use of mask design
        else:
            par['calibrations']['slitedges']['use_maskdesign'] = True
            # use dither info in the header as the default offset
            par['reduce']['slitmask']['use_dither_offset'] = True
            # Assign RA, DEC, OBJNAME to detected objects
            par['reduce']['slitmask']['assign_obj'] = True
            # force extraction of undetected objects
            par['reduce']['slitmask']['extract_missing_objs'] = True
            if 'long2pos' in decker:
                # exclude the random slits outside the long2pos from slit tracing
                par['calibrations']['slitedges']['exclude_regions'] = (
                    [f'1:0:{pix_start}', f'1:{pix_end}:2040']
                )
                # assume that the main target is always detected, i.e., skipping force extraction
                par['reduce']['slitmask']['extract_missing_objs'] = False
            # set offsets for coadd2d
            par['coadd2d']['offsets'] = 'maskdef_offsets'

        # wavelength calibration
        supported_filters = ['Y', 'J', 'J2', 'H', 'K']
        # using OH lines
        if 'long2pos_specphot' not in decker and filter in supported_filters:
            par['calibrations']['wavelengths']['method'] = 'full_template'
            par['calibrations']['wavelengths']['sigdetect'] = 10.
            # templates
            match filter:
                case 'Y':
                    par['calibrations']['wavelengths']['lamps'] = ['OH_MOSFIRE_Y']
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_OH_Y.fits'
                case 'J':
                    par['calibrations']['wavelengths']['lamps'] = ['OH_MOSFIRE_J']
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_OH_J.fits'
                case 'J2':
                    par['calibrations']['wavelengths']['lamps'] = ['OH_MOSFIRE_J']
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_OH_J2.fits'
                case 'H':
                    par['calibrations']['wavelengths']['lamps'] = ['OH_MOSFIRE_H']
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_OH_H.fits'
                case 'K':
                    par['calibrations']['wavelengths']['lamps'] = ['OH_MOSFIRE_K']
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_OH_K.fits'

        # using arc lines (we use this as default only for long2pos_specphot mask)
        elif 'long2pos_specphot' in decker and filter in supported_filters:
            par['calibrations']['wavelengths']['lamps'] = ['Ar_IR_MOSFIRE', 'Ne_IR_MOSFIRE']
            par['calibrations']['wavelengths']['method'] = 'full_template'
            # templates
            match filter:
                case 'Y':
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_arcs_Y.fits'
                case 'J':
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_arcs_J.fits'
                case 'J2':
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_arcs_J2.fits'
                case 'H':
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_arcs_H.fits'
                case 'K':
                    par['calibrations']['wavelengths']['reid_arxiv'] = 'keck_mosfire_arcs_K.fits'

        # Return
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
        self.meta['target'] = dict(ext=0, card='TARGNAME')
        self.meta['decker'] = dict(ext=0, card='MASKNAME')
        self.meta['binning'] = dict(ext=0, card=None, default='1,1')

        self.meta['mjd'] = dict(ext=0, card='MJD-OBS')
        self.meta['exptime'] = dict(ext=0, card='TRUITIME')
        self.meta['airmass'] = dict(ext=0, card='AIRMASS')
        # Extras for config and frametyping
        self.meta['dispname'] = dict(ext=0, card='OBSMODE')
        self.meta['idname'] = dict(card=None, compound=True)
        self.meta['frameno'] = dict(ext=0, card='FRAMENUM')
        self.meta['object'] = dict(ext=0, card='OBJECT')
        # The following 3 metas (decker_secondary, slitwid, slitlength) are introduced
        # only to reduce data (LONGSLIT and long2pos) with calibrations taken with
        # a different decker ('MASKNAME')
        # decker_secondary is different than decker (MASKNAME) only for 'LONGSLIT' masks
        self.meta['decker_secondary'] = dict(card=None, compound=True)
        # slit width, defined only for 'LONGSLIT' masks
        self.meta['slitwid'] = dict(card=None, compound=True, rtol=0.1)
        # slit length in numbers of CSU, defined only for only for 'LONGSLIT' masks
        self.meta['slitlength'] = dict(card=None, compound=True, rtol=0.1)
        # slit start and end pixels, defined only for 'LONGSLIT' masks
        self.meta['slitrange'] = dict(card=None, compound=True, rtol=0.1)
        # Filter
        self.meta['filter1'] = dict(ext=0, card='FILTER')
        # Lamps on/off or Ar/Ne
        self.meta['lampstat01'] = dict(card=None, compound=True)

        # Dithering
        self.meta['dithpat'] = dict(ext=0, card='PATTERN')
        self.meta['dithpos'] = dict(ext=0, card='FRAMEID')
        self.meta['dithoff'] = dict(card=None, compound=True)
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
        if meta_key == 'decker_secondary':
            # decker_secondary is different than decker (MASKNAME) only for 'LONGSLIT' masks
            maskname = headarr[0].get('MASKNAME')
            if 'LONGSLIT' in maskname:
                return maskname.split('(')[0].split('-')[0]
            else:
                return maskname
        if meta_key == 'slitlength':
            # slitlength is defined only for 'LONGSLIT' masks since this info is generally
            # included in the slitmask name (MASKNAME) of 'LONGSLIT' masks and
            # it's useful to associate science frames to calibrations taken with different MASKNAME
            maskname = headarr[0].get('MASKNAME')
            if 'LONGSLIT' in maskname and 'x' in maskname:
                return maskname.split('(')[0].split('x')[0].split('-')[1]
            else:
                return None

        if meta_key == 'slitrange':
            # slitrange is defined only for 'LONGSLIT' masks since this info is generally
            # included in the slitmask name (MASKNAME) of 'LONGSLIT' masks and
            # it's useful to associate science frames to calibrations taken with different MASKNAME
            maskname = headarr[0].get('MASKNAME')
            if 'LONGSLIT' in maskname and ('LONGSLIT-46x' not in maskname) and ('x' in maskname):
                # A PypeIt product header (spec1d, spec2d) carries the SLITRANGE card written from the
                # metadata table but not the CSU bar cards that find_longslit_pos reads; use it, so that
                # pypeit_sensfunc (config_specific_par on the spec1d header) works on a short long slit
                # such as LONGSLIT-3x0.7 (keck-etcs plan S23d, 2026-10-27).
                if headarr[0].get('SLITRANGE') is not None:
                    return str(headarr[0]['SLITRANGE'])
                # find the spat pixel positions where the longslit starts and ends
                pix_start, pix_end = self.find_longslit_pos(headarr[0])
            elif 'long2pos' in maskname:
                pix_start, pix_end = self._long2pos_pos()
            else:
                pix_start, pix_end = 0,-1
            return f"{pix_start}:{pix_end}"

        if meta_key == 'slitwid':
            # slitwid is defined only for 'LONGSLIT' masks since this info is generally
            # included in the slitmask name (MASKNAME) of 'LONGSLIT' masks and
            # it's useful to associate science frames to calibrations taken with different MASKNAME
            maskname = headarr[0].get('MASKNAME')
            if 'LONGSLIT' in maskname and 'x' in maskname:
                return maskname.split('(')[0].split('x')[1]
            else:
                return None

        if meta_key == 'idname':
            FLATSPEC = headarr[0].get('FLATSPEC')
            PWSTATA7 = headarr[0].get('PWSTATA7')
            PWSTATA8 = headarr[0].get('PWSTATA8')
            if FLATSPEC == 0 and PWSTATA7 == 0 and PWSTATA8 == 0 and headarr[0].get('FILTER') != 'Dark':
                if 'Flat' in headarr[0].get('OBJECT'):
                    return 'flatlampoff'
                else:
                    return 'object'
            elif FLATSPEC == 0 and headarr[0].get('FILTER') == 'Dark':
                return 'dark'
            elif FLATSPEC == 1:
                return 'flatlamp'
            elif PWSTATA7 == 1 or PWSTATA8 == 1:
                return 'arclamp'
            else:
                log.warning('Header keyword FLATSPEC, PWSTATA7, or PWSTATA8 may not exist')
                return 'unknown'
        if meta_key == 'lampstat01':
            if headarr[0].get('PWSTATA7') == 1 or headarr[0].get('PWSTATA8') == 1:
                lamps = []
                if headarr[0].get('PWSTATA7') == 1:
                    lamps.append(headarr[0].get('PWLOCA7')[:2])
                if headarr[0].get('PWSTATA8') == 1:
                    lamps.append(headarr[0].get('PWLOCA8')[:2])
                return ','.join(lamps)
            elif headarr[0].get('FLATSPEC') == 1 or headarr[0].get('FLSPECTR') == 'on':
                return 'on'
            else:
                return 'off'

        if meta_key == 'dithoff':
            if headarr[0].get('YOFFSET') is not None:
                return headarr[0].get('YOFFSET')
            else:
                return 0.0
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
        return ['decker_secondary', 'slitlength', 'slitwid', 'dispname', 'filter1']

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
        return ['MASKNAME', 'OBSMODE', 'FILTER']

    def modify_config(self, row, cfg):
        """

        Modify the configuration dictionary for a given frame. This method is
        used in :func:`~pypeit.metadata.PypeItMetaData.set_configurations` to
        modify in place the configuration requirement to assign a specific frame
        to the current setup.

        This is needed for the reduction of 'LONGSLIT' and 'long2pos' data,
        which often use calibrations taken with a different decker (MASKNAME).

            - For the 'LONGSLIT' masks, when we are assigning a configuration to
              a calibration file that was taken with the longest slit available
              (46 CSUs), since these calibrations are generally used for the
              reduction of science frames with shorter slits, we remove the
              configuration requirement on the slit length for the current file.

            - For the 'long2pos' masks, when we are assigning a configuration to
              a calibration file that was taken with the 'long2pos' mask, since
              these calibrations are generally used for the reduction of science
              frames taken with 'long2pos_specphot' masks, we modify the
              configuration requirement on the decker_secondary for the current
              file.

        Args:
            row (`astropy.table.Row`_):
                The table row with the metadata for one frame.
            cfg (:obj:`dict`):
                Dictionary with metadata associated to a specific configuration.

        Returns:
            :obj:`dict`: modified dictionary with metadata associated to a
            specific configuration.
        """
        if row['decker'] is not None \
                and cfg['decker_secondary'] is not None \
                and 'LONGSLIT' in row['decker'] \
                and 'LONGSLIT' in cfg['decker_secondary'] \
                and 'science' not in row['frametype'] \
                and 'standard' not in row['frametype'] \
                and row['slitlength'] == 46.:
            cfg2 = copy.deepcopy(cfg)
            cfg2.pop('slitlength')
            return cfg2
        if row['decker'] is not None \
                and cfg['decker_secondary'] is not None \
                and 'long2pos' in row['decker'] \
                and 'long2pos' in cfg['decker_secondary'] \
                and 'science' not in row['frametype'] \
                and 'standard' not in row['frametype']:
            cfg2 = copy.deepcopy(cfg)
            cfg2['decker_secondary'] = 'long2pos'
            return cfg2
        return cfg

    def get_comb_group(self, fitstbl):
        """
        Automatically assign combination groups and background images by parsing
        known dither patterns.

        This method is used in
        :func:`~pypeit.metadata.PypeItMetaData.set_combination_groups`, and
        directly modifies the ``comb_id`` and ``bkg_id`` columns in the provided
        table.

        Specifically here, this method parses the dither pattern of the
        science/standard frames in a given calibration group and assigns to each
        of them a comb_id and a bkg_id. The known dither patterns are: "Slit
        Nod", "Mask Nod", "ABA'B'", "ABAB", "ABBA", "long2pos_specphot", and
        "Stare". Note that the frames in the same dither positions (A positions
        or B positions) of each "ABAB" or "ABBA" sequence are 2D coadded
        (without optimal weighting) before the background subtraction, while for
        the other dither patterns, the frames in the same dither positions are
        not coadded.

        For "long2pos_specphot" masks, the ``comb_id`` and a ``bkg_id`` are
        assigned such that one of the two frames with spectra taken using the
        narrower slit is used as the background frame and subtracted from the
        frame with spectra taken using the wider slit.

        Args:
            fitstbl(`astropy.table.Table`_):
                The table with the metadata for all the frames.

        Returns:
            `astropy.table.Table`_: modified fitstbl.
        """
        #TODO incorporate parse_dither_pattern() here.

        # find index of fitstbl that contains science and standard frames
        # where science
        sci_idx = np.array(['science' in _tab for _tab in fitstbl['frametype']])
        # where standard
        std_idx = np.array(['standard' in _tab for _tab in fitstbl['frametype']])

        sci_std_idx = [sci_idx, std_idx]
        # loop over the science and standard frames
        for idx in sci_std_idx:
            setups = np.unique(fitstbl[idx]['setup'])
            # loop over the setups
            for setup in setups:
                in_cfg = idx & np.array([setup in _set for _set in fitstbl['setup']])
                if len(fitstbl[in_cfg]) == 1:
                    continue
                # how many dither patterns are used for the selected science/standard frames?
                uniq_dithpats = np.unique(fitstbl[in_cfg]['dithpat'])
                # loop through the dither patterns
                for dpat in uniq_dithpats:
                    if dpat == 'none':
                        continue
                    # where this dpat
                    dpat_idx = in_cfg & (fitstbl['dithpat'] == dpat) & \
                               np.array([dithpos in ["A", "B", "A'", "B'"] for dithpos in fitstbl['dithpos']])

                    # compute comb_id
                    if len(fitstbl[dpat_idx]) > 1:
                        # get default combid and bkgid
                        combid = np.copy(fitstbl['comb_id'][dpat_idx].data)
                        bkgid = np.copy(fitstbl['bkg_id'][dpat_idx].data)
                        dpos = fitstbl[dpat_idx]['dithpos']

                        if "long2pos_specphot" in fitstbl[dpat_idx]['decker']:
                            doff = fitstbl[dpat_idx]['dithoff']
                            # find the starting index of the BAA sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "A"))[0]
                            for i in dpos_idx:
                                # make sure that that dither offsets are correct
                                if i < len(dpos)-2 and doff[i] == 0. and abs(doff[i+1]) > 0. and doff[i+1] == -doff[i+2]:
                                    bkgid[i] = combid[i+1]
                                    bkgid[i+1] = combid[i+2]
                                    bkgid[i+2] = combid[i+1]

                        elif "long2pos" in fitstbl[dpat_idx]['decker']:
                            # find the starting index of the BA sequence
                            dpos_idx = np.where((dpos == "B") & (np.roll(dpos, -1) == "A"))[0]
                            for i in dpos_idx:
                                # exclude when np.roll counts the 1st element of dpos to be in a
                                # sequence with the last element
                                if i < len(dpos) - 1:
                                    bkgid[i] = combid[i + 1]
                                    bkgid[i + 1] = combid[i]

                        elif dpat in ["Slit Nod", "Mask Nod"]:
                            # find the starting index of the AB sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B"))[0]
                            for i in dpos_idx:
                                # exclude when np.roll counts the 1st element of dpos to be in a
                                # sequence with the last element
                                if i < len(dpos)-1:
                                    bkgid[i] = combid[i+1]
                                    bkgid[i+1] = combid[i]

                        elif dpat == "ABA'B'":
                            # find the starting index of the ABA'B' sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "A'") & (np.roll(dpos, -3) == "B'"))[0]
                            for i in dpos_idx:
                                if i < len(dpos) - 3:
                                    bkgid[i] = combid[i+1]
                                    bkgid[i+1] = combid[i]
                                    bkgid[i+2] = bkgid[i+3]
                                    bkgid[i+3] = bkgid[i+2]

                        elif dpat == "ABAB":
                            # find the starting index of the ABAB sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "A") & (np.roll(dpos, -3) == "B"))[0]
                            for i in dpos_idx:
                                if i < len(dpos) - 3:
                                    bkgid[i] = combid[i+1]
                                    bkgid[i+1] = combid[i]
                                    combid[i+2] = combid[i]
                                    bkgid[i+2] = bkgid[i]
                                    combid[i+3] = combid[i+1]
                                    bkgid[i+3] = bkgid[i+1]

                        elif dpat == "ABBA":
                            # find the starting index of the ABBA sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "B") & (np.roll(dpos, -3) == "A"))[0]
                            for i in dpos_idx:
                                if i < len(dpos) - 3:
                                    bkgid[i] = combid[i+1]
                                    bkgid[i+1] = combid[i]
                                    combid[i+2] = combid[i+1]
                                    bkgid[i+2] = bkgid[i+1]
                                    combid[i+3] = combid[i]
                                    bkgid[i+3] = bkgid[i]

                        # if dpat is "Stare" try to find a sequence using dpos
                        elif dpat == "Stare":
                            # find the starting index of a possible ABBA sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "B") & (np.roll(dpos, -3) == "A"))[0]
                            if dpos_idx.size > 0:
                                for i in dpos_idx:
                                    if i < len(dpos) - 3:
                                        bkgid[i] = combid[i+1]
                                        bkgid[i+1] = combid[i]
                                        combid[i+2] = combid[i+1]
                                        bkgid[i+2] = bkgid[i+1]
                                        combid[i+3] = combid[i]
                                        bkgid[i+3] = bkgid[i]
                            # find the starting index of a possible ABA'B' sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B") &
                                                (np.roll(dpos, -2) == "A'") & (np.roll(dpos, -3) == "B'"))[0]
                            if dpos_idx.size > 0:
                                for i in dpos_idx:
                                    if i < len(dpos) - 3:
                                        bkgid[i] = combid[i+1]
                                        bkgid[i+1] = combid[i]
                                        bkgid[i+2] = bkgid[i+3]
                                        bkgid[i+3] = bkgid[i+2]
                            # find the starting index of a possible AB sequence
                            dpos_idx = np.where((dpos == "A") & (np.roll(dpos, -1) == "B"))[0]
                            if dpos_idx.size > 0:
                                for i in dpos_idx:
                                    # exclude when np.roll counts the 1st element of dpos to be in a
                                    # sequence with the last element
                                    if i < len(dpos)-1:
                                        bkgid[i] = combid[i+1]
                                        bkgid[i+1] = combid[i]

                        # assign bkgid for files that deviate from general a sequence
                        for i in range(len(fitstbl[dpat_idx])):
                            # if A frame doesn't have bkgid assigned
                            if bkgid[i] == -1 and \
                            (fitstbl[dpat_idx]['dithpos'][i] == "A" or fitstbl[dpat_idx]['dithpos'][i] == "A'"):
                                # find closest (in mjd) B frame to subtract from this A
                                if fitstbl[dpat_idx]['dithpos'][i] == "A":
                                    pos_idx = fitstbl[dpat_idx]['dithpos'] == "B"
                                elif fitstbl[dpat_idx]['dithpos'][i] == "A'":
                                    pos_idx = fitstbl[dpat_idx]['dithpos'] == "B'"
                                if np.any(pos_idx):
                                    close_idx = np.argmin(np.absolute(fitstbl[dpat_idx][pos_idx]['mjd'] - fitstbl[dpat_idx]['mjd'][i]))
                                    bkgid[i] = combid[pos_idx][close_idx]
                            # if B frame doesn't have bkgid assigned
                            if bkgid[i] == -1 and \
                            (fitstbl[dpat_idx]['dithpos'][i] == "B" or fitstbl[dpat_idx]['dithpos'][i] == "B'"):
                                # find closest (in mjd) A frame to subtract from this B
                                if fitstbl[dpat_idx]['dithpos'][i] == "B":
                                    pos_idx = np.where(fitstbl[dpat_idx]['dithpos'] == "A")[0]
                                elif fitstbl[dpat_idx]['dithpos'][i] == "B'":
                                    pos_idx = np.where(fitstbl[dpat_idx]['dithpos'] == "A'")[0]
                                if np.any(pos_idx):
                                    close_idx = np.argmin(np.absolute(fitstbl[dpat_idx][pos_idx]['mjd'] - fitstbl[dpat_idx]['mjd'][i]))
                                    bkgid[i] = combid[pos_idx][close_idx]
                        fitstbl['bkg_id'][dpat_idx] = bkgid
                        fitstbl['comb_id'][dpat_idx] = combid

        return fitstbl

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard PypeIt file.

        Returns:
            :obj:`list`: The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
#        pypeit_keys = super().pypeit_file_keys()
#        # TODO: Why are these added here? See
#        # pypeit.metadata.PypeItMetaData.set_pypeit_cols
#        pypeit_keys += [calib', 'comb_id', 'bkg_id']
#        return pypeit_keys
        pypeit_keys = super().pypeit_file_keys()
        pypeit_keys.remove('decker_secondary')
        pypeit_keys.remove('slitwid')
        pypeit_keys.remove('slitlength')
        return pypeit_keys + ['slitrange', 'lampstat01', 'dithpat', 'dithpos', 'dithoff', 'frameno']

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
        if ftype in ['science', 'standard']:
            return good_exp & (fitstbl['idname'] == 'object')
        if ftype in ['bias', 'dark']:
            return good_exp & (fitstbl['lampstat01'] == 'off') & (fitstbl['idname'] == 'dark')
        if ftype in ['lampoffflats']:
            return good_exp & (fitstbl['lampstat01'] == 'off') & (fitstbl['idname'] == 'flatlampoff')
        if ftype in ['illumflat', 'pixelflat', 'trace']:
            # Flats and trace frames are typed together
            return good_exp & (fitstbl['lampstat01'] == 'on') & (fitstbl['idname'] == 'flatlamp')
        if ftype == 'pinhole':
            # Don't type pinhole frames
            return np.zeros(len(fitstbl), dtype=bool)
        if ftype in ['arc', 'tilt']:
            # TODO: This is a kludge.  Allow science frames to also be
            # classified as arcs
            is_arc = fitstbl['idname'] == 'arclamp'
            is_obj = (fitstbl['lampstat01'] == 'off') & (fitstbl['idname'] == 'object') & ('long2pos_specphot' not in fitstbl['decker'])
            return good_exp & (is_arc | is_obj)
        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)

    # TODO: Is this supposed to be deprecated in favor of get_comb_group?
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
        dither_pattern = []
        dither_id = []
        for ifile, file in enumerate(file_list):
            hdr = fits.getheader(file, self.primary_hdrext if ext is None else ext)
            dither_pattern.append(hdr['PATTERN'])
            dither_id.append(hdr['FRAMEID'])
            offset_arcsec[ifile] = hdr['YOFFSET']
        return np.array(dither_pattern), np.array(dither_id), np.array(offset_arcsec)

    def tweak_standard(self, wave_in, counts_in, counts_ivar_in, gpm_in, meta_table,
                       trim_std_pixs=None, log10_blaze_function=None, debug=False):
        """

        This routine is for performing instrument/disperser specific tweaks to standard stars so that sensitivity
        function fits will be well behaved. For example, masking second order light. For instruments that don't
        require such tweaks it will just return the inputs, but for instruments that do this function is overloaded
        with a method that performs the tweaks.

        NOTE: if the `trim_std_pixs` parameter is not None, then the standard star spectrum will be only trimmed
        by the specified number of pixels at the start and end of the spectrum, and no other tweaks will be
        performed.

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

        if trim_std_pixs is not None:
            return super().tweak_standard(wave_in, counts_in, counts_ivar_in, gpm_in, meta_table,
                                          trim_std_pixs=trim_std_pixs, log10_blaze_function=log10_blaze_function)

        # Could check the wavelenghts here to do something more robust to header/meta data issues
        if 'Y-spectroscopy' in meta_table['DISPNAME']:
            #wave_out = np.copy(wave_in)
            #counts_out = np.copy(counts_in)
            #counts_ivar_out = np.copy(counts_ivar_in)
            #gpm_out = np.copy(gpm_in)
            # The blue edge and red edge of the detector are contaiminated by higher order light. These are masked
            # by hand.
            #second_order_region= (wave_in < 9520.0) | (wave_in > 11256.0)
            #gpm_out = gpm_in & np.logical_not(second_order_region)

            # Use a sigmoid function to apodize the spectrum smoothly in the regions where it is bad.
            #dlam = 10.0 # width that determines how shaprly  apodization occurs
            #sigmoid_blue_arg = (wave_in - wave_blue)/dlam
            #sigmoid_red_arg = (wave_red - wave_in)/dlam

            #sigmoid_apodize = special.expit(sigmoid_blue_arg) * special.expit(sigmoid_red_arg)
            #counts = counts_in*sigmoid_apodize
            # No we apodize only the flux. Since there are more counts in the in the unapodized spectrum, there is also
            # more variance in the original counts_ivar_in, and so in this way the S/N ratio is naturally reduced
            # in this region. There is not an obvious way to tweak the error vector here, and we don't to just mask
            # since then the polynomial fits go crazy at the boundaries. This is a reasonable compromise to not mask the
            # counts_ivar_in. The flux is bogus in the regions we are apodizing, so it does not really matter what we do,
            # it is better than operating on the original bogus flux.

            # Inflat the errors in the apodized region so that they don't inform the fits much
            #apo_pix = (sigmoid_apodize < 0.95)
            #mean_counts, med_counts, sigma_counts = sigma_clipped_stats(counts_in[np.logical_not(apo_pix)], sigma=3.0)
            #sigma_apo = med_counts/20.0 # roughly S/N ratio 20 in the apodized region
            #counts_ivar[apo_pix] = 1.0/sigma_apo**2
            #sigma_apo = np.sqrt(np.abs(counts[apo_pix]))
            #counts_ivar[apo_pix] = utils.inverse(sigma_apo**2)
            #counts_ivar[apo_pix] = utils.clip_ivar(counts[apo_pix], counts_ivar_in[apo_pix], 10.0, mask=gpm_in[apo_pix])
            wave_blue = 9520.0  # blue wavelength below which there is contamination
            wave_red = 11256.0  # red wavelength above which the spectrum is contaminated

        elif 'J2-spectroscopy' in meta_table['DISPNAME']:
            wave_blue = 11170.0  # blue wavelength below which there is contamination
            wave_red = 12600.0  # red wavelength above which the spectrum is contaminated

        else:
            # keep everything the same
            wave_blue = -np.inf
            wave_red = np.inf

        second_order_region= (wave_in < wave_blue) | (wave_in > wave_red)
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

        return wave, counts, counts_ivar, gpm, log10_blaze_function_out

        #if debug:
        #    from matplotlib import pyplot as plt
        #    counts_sigma = np.sqrt(utils.inverse(counts_ivar_in))
        #    plt.plot(wave_in, counts, color='red', alpha=0.7, label='apodized flux')
        #    plt.plot(wave_in, counts_in, color='black', alpha=0.7, label='flux')
        #    plt.plot(wave_in, counts_sigma, color='blue', alpha=0.7, label='flux')
        #    plt.axvline(wave_blue, color='blue')
        #    plt.axvline(wave_red, color='red')
        #    plt.legend()
        #    plt.show()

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
            Keck/MOSFIRE.

        Returns
        -------
        :class:`~pypeit.spectrographs.slitmask.SlitMask`
            The slitmask data read from the file. The returned object is the
            same as :attr:`slitmask`.
        """
        # Open the file
        hdu = io.fits_open(filename)

        # load slitmask info
        targs = hdu['Target_List'].data
        ssl = read_slit_list(hdu, 'Science_Slit_List')
        msl = read_slit_list(hdu, 'Mechanical_Slit_List')
        # some needed cleanup (blank rows; the lists are padded to the CSU length)
        ssl = ssl[ssl['Slit_Number'] != '']
        msl = msl[msl['Slit_Number'] != '']

        # Book keeping: Count and check that the # of objects in the SSL matches that of the MSL
        # and if we recover the total number of CSUs
        numslits = np.zeros(len(ssl))
        for i in range(len(ssl)):
            slit = ssl[i]
            numslits[i] = np.where(slit['Target_Name'] == msl['Target_in_Slit'])[0].size

        if (numslits.sum() != self._CSUnumslits()) and ('LONGSLIT' not in self.get_meta_value(filename, 'decker')) \
                and ('long2pos' not in self.get_meta_value(filename, 'decker')):
            raise PypeItError('The number of allocated CSU slits does not match the number of possible slits. '
                       'Slitmask design matching not possible. Turn parameter `use_maskdesign` off')

        targ_dist_center = np.array(ssl['Target_to_center_of_slit_distance'], dtype=float)

        slit_centers = np.array(ssl['Slit_length'], dtype=float) / 2.
        # Some # adjustment for long2pos
        if 'long2pos' in self.get_meta_value(filename, 'decker'):
            slit_centers_wrong = np.array(ssl['Slit_length'], dtype=float) / 2.
            # correct slit length
            ssl['Slit_length'] = self._long2pos_slits_length()
            slit_centers = np.array(ssl['Slit_length'], dtype=float) / 2.
            centers_diff = slit_centers - slit_centers_wrong
            targ_dist_center[0] -= centers_diff[0]
            targ_dist_center[2] += centers_diff[2]

        # Projected distance (in arcsec) of the object from the left and right (top and bot) edges of the slit
        topdist = np.round(slit_centers + targ_dist_center, 3)
        botdist = np.round(slit_centers - targ_dist_center, 3)

        # Find the index to map the objects in the Science Slit List and the Target list
        indx = utils.index_of_x_eq_y(targs['Target_Name'], ssl['Target_Name'])
        targs_mtch = targs[indx]
        obj_ra = targs_mtch['RA_Hours']+' '+targs_mtch['RA_Minutes']+' '+targs_mtch['RA_Seconds']
        obj_dec = targs_mtch['Dec_Degrees']+' '+targs_mtch['Dec_Minutes']+' '+targs_mtch['Dec_Seconds']
        obj_ra, obj_dec = meta.convert_radec(obj_ra, obj_dec)
        objname = [item.strip() for item in ssl['Target_Name']]
        #   - Pull out the slit ID, object ID, name, object coordinates, top and bottom distance
        objects = np.array([np.array(ssl['Slit_Number'], dtype=int),
                           np.zeros(ssl['Slit_Number'].size, dtype=int),   # no object ID
                           obj_ra,
                           obj_dec,
                           objname,
                           np.array(targs_mtch['Magnitude'], dtype=float),
                           ['None']*ssl['Slit_Number'].size,       # no magnitude band
                           topdist,
                           botdist]).T

        # PA corresponding to positive x on detector (spatial)
        posx_pa = hdu[0].header['SKYPA2']
        if posx_pa < 0.:
            posx_pa += 360.

        slit_ra = ssl['Slit_RA_Hours']+' '+ssl['Slit_RA_Minutes']+' '+ssl['Slit_RA_Seconds']
        slit_dec = ssl['Slit_Dec_Degrees']+' '+ssl['Slit_Dec_Minutes']+' '+ssl['Slit_Dec_Seconds']
        slit_ra, slit_dec = meta.convert_radec(slit_ra, slit_dec)

        # Instantiate the slit mask object and return it
        self.slitmask = SlitMask(np.array([np.zeros(ssl['Slit_Number'].size),   # mosfire maskdef has not slit corners
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size),
                                           np.zeros(ssl['Slit_Number'].size)]).T.reshape(-1,4,2),
                                 slitid=np.array(ssl['Slit_Number'], dtype=int),
                                 align=ssl['Target_Name'] == 'posB',
                                 science=ssl['Target_Name'] != 'posB',
                                 onsky=np.array([slit_ra,
                                                 slit_dec,
                                                 np.array(ssl['Slit_length'], dtype=float),
                                                 np.array(ssl['Slit_width'], dtype=float),
                                                 np.array([round(hdu[0].header['SKYPA3'],2)]*ssl['Slit_Number'].size)]).T,
                                 objects=objects,
                                 posx_pa=posx_pa)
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
            Detector number.  Ignored for Keck/MOSFIRE.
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
        if filename is None:
            raise PypeItError('The name of a science file should be provided for Keck/MOSFIRE.')
        self.get_slitmask(filename)

        if self.slitmask is None:
            raise PypeItError('Unable to read slitmask design info. Provide a file.')

        platescale = self.get_detector_par(det=1)['platescale']
        slit_gap = self._slit_gap(platescale)

        # build an array of values containing the bottom (right) edge of the slits
        # starting edge
        edge = self._starting_edge(filename)
        bot_edges = np.array([edge], dtype=int)
        for i in range(self.slitmask.nslits - 1):
            # target is the slit number
            edge -= (self.slitmask.onsky[:,2][i]/platescale + slit_gap)
            bot_edges = np.append(bot_edges, np.round(edge))
        if bot_edges[-1] < 0:
            bot_edges[-1] = 1

        # build an array of values containing the top (left) edge of the slits
        top_edges = bot_edges - np.round(self.slitmask.onsky[:,2]/platescale)
        if top_edges[-1] < 0:
            top_edges[-1] = 1

        # Sort slits from left to right
        sortindx = np.argsort(self.slitmask.slitid[::-1])

        # This print a QA table with info on the slits sorted from left to right.
        if not debug:
            num = 0
            log.info('Expected slits')
            log.info('*' * 18)
            log.info('{0:^6s} {1:^12s}'.format('N.', 'Slit_Number'))
            log.info('{0:^6s} {1:^12s}'.format('-' * 5, '-' * 13))
            for i in range(sortindx.shape[0]):
                log.info('{0:^6d} {1:^12d}'.format(num, self.slitmask.slitid[sortindx][i]))
                num += 1
            log.info('*' * 18)

        # If instead we run this method in debug mode, we print more info
        if debug:
            num = 0
            log.info('Expected slits')
            log.info('*' * 92)
            log.info('{0:^5s} {1:^10s} {2:^12s} {3:^12s} {4:^16s} {5:^16s}'.format('N.', 'Slit_Number',
                                                                                    'slitLen(arcsec)',
                                                                                    'slitWid(arcsec)',
                                                                                    'top_edges(pix)',
                                                                                    'bot_edges(pix)'))
            log.info('{0:^5s} {1:^10s} {2:^12s} {3:^12s} {4:^16s} {5:^14s}'.format('-' * 4, '-' * 13, '-' * 11,
                                                                                    '-' * 11, '-' * 18, '-' * 15))
            for i in range(sortindx.size):
                log.info('{0:^5d}{1:^14d} {2:^9.3f} {3:^12.3f}    {4:^16.2f} {5:^14.2f}'.format(num,
                            self.slitmask.slitid[sortindx][i], self.slitmask.onsky[:,2][sortindx][i],
                            self.slitmask.onsky[:,3][sortindx][i], top_edges[sortindx][i], bot_edges[sortindx][i]))
                num += 1
            log.info('*' * 92)

        return top_edges, bot_edges, sortindx, self.slitmask

    @staticmethod
    def _CSUnumslits():
        """
        Returns:
            :obj:int: Number of CSUs always used by MOSFIRE in the slitmask

        """
        return 46

    @staticmethod
    def _slit_gap(platescale):
        """
        Args:
            platescale (:obj:`float`): platescale for the current detector

        Returns:
            :obj:float: Gap between each slit. The unit is pixels if platescale is provided otherwise it is arcsec.

        """

        return round(0.97 / platescale) if platescale is not None else 0.97

    @staticmethod
    def _CSUlength(platescale):
        """
        Args:
            platescale (:obj:`float`): platescale for the current detector

        Returns:
            :obj:float: Nominal length of each CSU. The unit is pixels if platescale is provided otherwise it is arcsec.

        """

        return 7.01/platescale if platescale is not None else 7.01

    @staticmethod
    def _starting_edge(scifile):
        """
        Provides the slit edge from where to start when extracting the prediction from the slitmask design

        Args:
            scifile (:obj:`str`):
                The filename of the science frame.

        Returns:
            :obj:int: Pixel position of the starting edge
        """
        hdu = io.fits_open(scifile)
        decker = hdu[0].header['MASKNAME']

        return 2034 if 'long2pos' not in decker else 1188

    @staticmethod
    def _long2pos_slits_length():
        """

        Returns:
            :obj:`tuple`: Three float numbers indicating the length in arcsec of the three slits in the long2pos mask

        """
        return '22.970', '7.010', '22.970'

    @staticmethod
    def _long2pos_pos():
        """

        Returns:
            :obj:`tuple`: Two integer number indicating the x position of the
            beginning and the end of the three slits forming the long2pos mask

        """
        return 880, 1190

    read_slit_list = staticmethod(read_slit_list)
    """Tolerant reader of the slit-list extensions; see :func:`read_slit_list`."""

    @staticmethod
    def long2pos_bar_widths(filename):
        """
        CSU bars of a ``long2pos_specphot`` frame: ``(slit_number, width,
        position)`` in decreasing slit number (the order of increasing spatial
        pixel on the detector), from the ``Mechanical_Slit_List`` extension;
        empty for other masks.
        """
        hdu = io.fits_open(filename)
        if 'long2pos_specphot' not in str(hdu[0].header.get('MASKNAME', '')):
            return []
        mech = read_slit_list(hdu, 'Mechanical_Slit_List')
        bars = [(int(r['Slit_Number']), float(r['Slit_width']), float(r['Position_of_Slit']))
                for r in mech if r['Slit_Number']]
        return sorted(bars, reverse=True)

    LONG2POS_POSB_BAR = 23
    """CSU bar of position B of the long2pos masks; it is centered on the reference spatial pixel ``CRPIX2``."""

    @staticmethod
    def long2pos_match_bars(bars, spat_id, crpix2, platescale):
        """
        Match the CSU bars of a ``long2pos_specphot`` mask to the traced slits
        by spatial position.

        The mask is CSU bars 20-26: bar 23 (position B) is centered on the
        reference spatial pixel ``CRPIX2`` and bar ``n`` is ``23 - n`` bar
        pitches (CSU length plus bar gap, 44 pixels) above it; the traced
        slits of 2014-06-01 (``CRPIX2`` 1035) are bars 26..20 at spatial
        pixels 902, 945, 989, 1033, 1078, 1122, 1165. A bar takes the traced
        slit whose center is within a third of a pitch of its expected
        position. A bar without a slit (bar 26 was not traced on 2014-06-01
        in H) and a slit without a bar (an 847-pixel spurious slit above the
        mask on 2015-09-17 in H) stay unmatched, where matching by count
        alone refused the whole mask and left every 4-arcsec bar with its
        own poor fit.

        Args:
            bars (:obj:`list`):
                ``(slit_number, width, position)`` tuples from
                :func:`long2pos_bar_widths`.
            spat_id (array-like):
                Spatial centers of the traced slits
                (:attr:`~pypeit.slittrace.SlitTraceSet.spat_id`).
            crpix2 (:obj:`float`):
                Header ``CRPIX2``, the reference spatial pixel.
            platescale (:obj:`float`):
                Header ``PSCALE`` [arcsec/pixel].

        Returns:
            :obj:`list`: One index into ``spat_id`` per bar, ``None`` when
            the bar has no traced slit. A slit serves at most one bar.
        """
        pitch = KeckMOSFIRESpectrograph._CSUlength(platescale) + KeckMOSFIRESpectrograph._slit_gap(platescale)
        centers = np.atleast_1d(np.asarray(spat_id, dtype=float))
        out, taken = [], set()
        for num, _, _ in bars:
            expect = float(crpix2) + (KeckMOSFIRESpectrograph.LONG2POS_POSB_BAR - int(num)) * pitch
            best = None
            for j in np.argsort(np.abs(centers - expect)):
                if abs(centers[j] - expect) >= pitch / 3.:
                    break
                if int(j) not in taken:
                    best = int(j)
                    break
            if best is not None:
                taken.add(best)
            out.append(best)
        return out

    @staticmethod
    def long2pos_bar_slits(filename, spat_id):
        """
        The CSU bars of a ``long2pos_specphot`` frame with their traced slits.

        Returns:
            :obj:`list`: ``(slit_number, width, position, slit_index)``
            tuples in decreasing slit number (increasing spatial pixel);
            ``slit_index`` is ``None`` for a bar without a traced slit (see
            :func:`long2pos_match_bars`). Empty for other masks.
        """
        bars = KeckMOSFIRESpectrograph.long2pos_bar_widths(filename)
        if not bars:
            return []
        hdr = io.fits_open(filename)[0].header
        idx = KeckMOSFIRESpectrograph.long2pos_match_bars(bars, spat_id, float(hdr['CRPIX2']),
                                                           float(hdr['PSCALE']))
        return [(n, w, p, i) for (n, w, p), i in zip(bars, idx)]

    def transfer_wavecal(self, final_fit, arccen, slits, par, lamps, arc_files=None):
        """
        Calibrate the 4-arcsec bars of ``long2pos_specphot`` from their
        0.7-arcsec neighbors.

        Each of positions A and C of the mask is three CSU bars, 0.7, 4.0 and
        0.7 arcsec wide, offset by 0.56 arcsec in the dispersion direction.
        Through a 4-arcsec bar the arc lines are flat-topped and about 22
        pixels wide, and ``full_template`` often fails on them (RMS of
        0.7-1.5 pixels on 2024-07-21 and 2014-06-01, against 0.02-0.07 in the
        0.7-arcsec bars). The narrow neighbors see the same lines shifted by
        a few pixels. For every 4-arcsec bar, the shift to each neighbor at
        the same position (within 1 arcsec) whose fit exists is measured by
        cross-correlating the bar's arc spectrum with the neighbor's,
        smoothed by the 4-arcsec line width, and the neighbors' identified
        lines, moved by their shifts, are refit (``input_only``) on the
        bar's pixel grid. The bars are matched to the traced slits by
        position (:func:`long2pos_match_bars`): a bar without a traced slit
        is skipped and a traced slit that is not a bar is ignored.

        See :func:`~pypeit.spectrographs.spectrograph.Spectrograph.transfer_wavecal`.
        """
        from scipy.ndimage import uniform_filter1d
        from pypeit.core.wavecal import waveio, wv_fitting, wvutils
        if arc_files is None or len(arc_files) == 0:
            return final_fit
        matched = []
        for f in arc_files:
            try:
                matched = self.long2pos_bar_slits(f, slits.spat_id)
            except (OSError, KeyError, ValueError):
                continue
            if matched:
                break
        if not matched:
            return final_fit
        nslits = arccen.shape[1]
        bars = [m[:3] for m in matched]
        idx = [m[3] for m in matched]
        missing = [m[0] for m in matched if m[3] is None]
        extra = sorted(set(range(nslits)) - {i for i in idx if i is not None})
        if missing or extra:
            log.warning(f'long2pos_specphot: {len(bars)} bars, {nslits} traced slits; '
                        + (f'bars without a traced slit: {missing}; ' if missing else '')
                        + (f'traced slits that are not bars: {[int(slits.spat_id[i]) for i in extra]}'
                           if extra else ''))
        line_lists, _, _ = waveio.load_line_lists(lamps, include_unknown=False,
                                                  lamps_wvrng=par['lamps_wvrng'])
        nspec = arccen.shape[0]
        # 4 arcsec in the dispersion direction, in pixels
        box = int(round(4.0 / self.get_detector_par(1)['platescale']))
        maxlag = 3 * box

        def contsub(s):
            return wvutils.arc_lines_from_spec(np.asarray(s, dtype=float))[4]

        for k, (num, width, pos) in enumerate(bars):
            if width < 2.0 or idx[k] is None:
                continue
            iw = idx[k]
            wide = contsub(arccen[:, iw])
            tcent, ids, used = [], [], []
            for kk in (k - 1, k + 1):
                if kk < 0 or kk >= len(bars) or idx[kk] is None or bars[kk][1] >= 2.0 \
                        or abs(bars[kk][2] - pos) > 1.0:
                    continue
                inn = idx[kk]
                fit = final_fit.get(str(inn))
                if fit is None or fit.pypeitfit is None:
                    continue
                narrow = uniform_filter1d(contsub(arccen[:, inn]), box)
                a = wide / (np.linalg.norm(wide) + 1e-30)
                b = narrow / (np.linalg.norm(narrow) + 1e-30)
                lags = np.arange(-maxlag, maxlag + 1)
                cc = np.array([np.sum(a[max(0, l):nspec + min(0, l)] * b[max(0, -l):nspec - max(0, l)])
                               for l in lags])
                j = int(np.argmax(cc))
                shift = float(lags[j])
                if 0 < j < len(lags) - 1:
                    den = cc[j - 1] - 2 * cc[j] + cc[j + 1]
                    if den != 0:
                        shift += 0.5 * (cc[j - 1] - cc[j + 1]) / den
                gpm = fit.pypeitfit.bool_gpm
                tcent.append(np.asarray(fit['pixel_fit'])[gpm] + shift)
                ids.append(np.asarray(fit['wave_fit'])[gpm])
                used.append(f'slit {slits.spat_id[inn]} (bar {bars[kk][0]}, shift {shift:+.2f} pix, '
                            f'cc {cc[j]:.3f}, RMS {fit.rms:.3f})')
            if not tcent:
                log.warning(f'long2pos_specphot: no calibrated 0.7-arcsec neighbor for the 4-arcsec '
                            f'bar {num} (slit {slits.spat_id[iw]}); its own solution is kept.')
                continue
            tcent = np.concatenate(tcent)
            ids = np.concatenate(ids)
            keep = (tcent > 0) & (tcent < nspec - 1)
            tcent, ids = tcent[keep], ids[keep]
            srt = np.argsort(tcent)
            tcent, ids = tcent[srt], ids[srt]
            disp = self.long2pos_line_dispersion(tcent, ids)
            n_final = wvutils.parse_param(par, 'n_final', iw)
            new = wv_fitting.iterative_fitting(
                arccen[:, iw], tcent, np.arange(len(tcent)), ids, line_lists, disp,
                match_toler=par['match_toler'], func=par['func'], n_first=par['n_first'],
                sigrej_first=par['sigrej_first'], n_final=n_final,
                sigrej_final=par['sigrej_final'], input_only=True)
            if new is None or not np.isfinite(new.rms):
                # 2022-03-13 K: a non-finite RMS cannot be written to the WaveCalib header
                log.warning(f'long2pos_specphot: the transferred fit failed for bar {num} '
                            f'(slit {slits.spat_id[iw]}); its own solution is kept.')
                continue
            old = final_fit.get(str(iw))
            old_rms = 'none' if old is None else f'{old.rms:.3f}'
            if old is not None and np.isfinite(old.rms) and old.rms <= new.rms:
                # 2015-09-17 H: the arc spectra of two 4-arcsec bars cross-correlate poorly with
                # their neighbors (cc 0.3) and the transferred fit is worse (RMS 1.5 and 5.9 pixels
                # against 0.3 and 0.2); the bar keeps the better of the two
                log.warning(f'long2pos_specphot: the fit transferred to the 4-arcsec bar {num} '
                            f'(slit {slits.spat_id[iw]}) from {"; ".join(used)} has RMS {new.rms:.3f} pix, '
                            f'worse than its own {old_rms}; its own solution is kept.')
                continue
            final_fit[str(iw)] = new
            log.info(f'long2pos_specphot: 4-arcsec bar {num} (slit {slits.spat_id[iw]}) calibrated from '
                     f'{"; ".join(used)}: {len(ids)} lines, RMS {new.rms:.3f} pix (own fit {old_rms})')
        return final_fit

    @staticmethod
    def long2pos_line_dispersion(tcent, ids):
        """
        Median dispersion (wavelength per pixel) of a merged line list.

        In :func:`transfer_wavecal` a 4-arcsec bar takes the identified lines
        of both 0.7-arcsec neighbors, shifted to its pixel grid. Sorted by
        pixel, the same line from the two neighbors often sits in adjacent
        entries a few pixels apart, so up to half of the consecutive
        wavelength differences are zero. When the two neighbors identified
        the same lines, the median of all the differences is then zero and
        the refit's RMS in pixels becomes infinite (2022-03-13 K, bar 25: 2 x
        27 lines). Only pairs of distinct lines enter the median.

        Args:
            tcent (`numpy.ndarray`_): Line centers in pixels, sorted.
            ids (`numpy.ndarray`_): Line wavelengths, in the order of ``tcent``.

        Returns:
            float: Median absolute dispersion; 1.0 if fewer than two
            distinct lines.
        """
        dw = np.diff(np.asarray(ids, dtype=float))
        dp = np.diff(np.asarray(tcent, dtype=float))
        ok = (dw != 0) & (dp != 0)
        return float(np.median(np.abs(dw[ok] / dp[ok]))) if np.any(ok) else 1.

    @staticmethod
    def alignment_box_rows(filename):
        """
        Detector rows (spatial pixels) covered by the alignment boxes of a
        LONGSLIT ``(align)`` mask.

        The ``(align)`` long-slit masks open one or more CSU bars to a wide
        (4 arcsec) alignment box (``Alignment_Slit_List`` extension), usually
        bar 23, the middle of the slit. Bar 1 is at the top of the long slit
        (highest row) and the bars step down by one CSU length plus the bar
        gap.

        Args:
            filename (:obj:`str`):
                Raw MOSFIRE file.

        Returns:
            :obj:`list`: ``(row_start, row_end, bar_row_ranges)`` tuples, one
            per alignment bar, where ``bar_row_ranges`` maps every bar of the
            long slit to its ``(row_start, row_end)``; empty if the file is
            not a LONGSLIT ``(align)`` frame or has no alignment slits.
        """
        hdu = io.fits_open(filename)
        hdr = hdu[0].header
        decker = str(hdr.get('MASKNAME', ''))
        if 'LONGSLIT' not in decker or '(align)' not in decker or 'x' not in decker:
            return []
        try:
            align = hdu['Alignment_Slit_List'].data
        except KeyError:
            return []
        bars = [int(str(b).strip()) for b in align['Slit_Number'] if str(b).strip()]
        if len(bars) == 0:
            return []
        platescale = hdr['PSCALE']
        csu = KeckMOSFIRESpectrograph._CSUlength(platescale)
        gap = KeckMOSFIRESpectrograph._slit_gap(platescale)
        _, pix_end = KeckMOSFIRESpectrograph.find_longslit_pos(hdr)
        nbars = int(decker.split('x')[0].split('-')[1])
        rows = {n: (pix_end - (n - 1) * (csu + gap) - csu, pix_end - (n - 1) * (csu + gap))
                for n in range(1, nbars + 1)}
        return [(rows[b][0], rows[b][1], rows) for b in bars if b in rows]

    def get_arc_extract_center(self, slitcen, slits, det, arc_files=None):
        """
        Move the arc extraction off the alignment box of LONGSLIT ``(align)``
        masks.

        On these masks the long slit has a wide alignment box in the middle,
        where the arc (OH) lines are several times broader than in the
        science slit (2024-12-30, ``LONGSLIT-46x1 (align)``: 16 instead of 4
        pixels), so the arc spectrum extracted at the slit center
        cross-correlates poorly with the templates. When the center of a slit
        at mid-detector falls within ``boxcar`` pixels of a box, the whole
        center trace is shifted by a constant to the center of the adjacent
        science bar on the nearer side that is not itself a box.

        See :func:`~pypeit.spectrographs.spectrograph.Spectrograph.get_arc_extract_center`.
        """
        if arc_files is None or len(arc_files) == 0:
            return slitcen
        boxes, rows = [], None
        for f in arc_files:
            try:
                b = self.alignment_box_rows(f)
            except (OSError, KeyError, ValueError):
                continue
            if b:
                boxes += [(lo, hi) for lo, hi, _ in b]
                rows = b[0][2]
        if not boxes:
            return slitcen
        boxes = sorted(set(boxes))
        box_bars = {n for n, r in rows.items() if r in boxes}
        margin = 3.
        adjusted = slitcen.copy()
        mid = slitcen.shape[0] // 2
        for i in range(slitcen.shape[1]):
            c = slitcen[mid, i]
            hit = [n for n in box_bars if rows[n][0] - margin <= c <= rows[n][1] + margin]
            if not hit:
                continue
            n = hit[0]
            cands = [m for m in (n - 1, n + 1) if m in rows and m not in box_bars]
            if not cands:
                continue
            new = min((0.5 * (rows[m][0] + rows[m][1]) for m in cands), key=lambda x: abs(x - c))
            adjusted[:, i] = slitcen[:, i] + (new - c)
            log.info(f'Slit {i}: arc extraction moved from spatial pixel {c:.1f} to {new:.1f}, '
                     f'off the alignment box of bar {n} (rows {rows[n][0]:.0f}-{rows[n][1]:.0f})')
        return adjusted

    @staticmethod
    def find_longslit_pos(hdr):
        """
        Given a MOSFIRE science raw file, find the position of the slit
        in the LONGSLIT slitmask

        Args:
            hdr: (:obj:`~astropy.io.fits.Header`):
                FITS header from which to pull information

        Returns:
            :obj:`tuple`: Two integer number indicating the x position of the
            beginning and the end of the slit.

        """
        # Read some values from header
        decker = hdr['MASKNAME']
        platescale = hdr['PSCALE']

        slit_gap = KeckMOSFIRESpectrograph._slit_gap(platescale)  # pixels
        CSUlength = KeckMOSFIRESpectrograph._CSUlength(platescale)  # pixels

        # Number of CSU used to make this longslit is recorded in the MASKNAME
        CSUnum = int(decker.split("x")[0].split('-')[1])
        slit_length = CSUnum * CSUlength + (CSUnum-1)*slit_gap
        if CSUnum % 2 == 0:
            pix_start = hdr['CRPIX2'] - (slit_length/2. + (CSUlength+slit_gap)/2. + 1)
            pix_end = hdr['CRPIX2'] + (slit_length/2. - (CSUlength+slit_gap)/2. + 1)
        else:
            pix_start = hdr['CRPIX2'] - (slit_length/2. + 1)
            pix_end = hdr['CRPIX2'] + (slit_length/2. + 1)

        return int(round(pix_start)), int(round(pix_end))
