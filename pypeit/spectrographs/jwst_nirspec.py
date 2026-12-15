"""
Module for JWST NIRSpec specific methods.

.. include:: ../include/links.rst
"""
import copy
import functools
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time

from pypeit import log
from pypeit import PypeItError
from pypeit import telescopes
from pypeit import utils
from pypeit import io
from pypeit.core import framematch
from pypeit.core import procimg
from pypeit.spectrographs import spectrograph
from pypeit.images import detector_container
from pypeit.images.imagebitmask import JWSTDQBitMask
from pypeit.images.mosaic import Mosaic
from pypeit.core.mosaic import build_image_mosaic_transform
from IPython import embed

# stdatamodels is a JWST dependency, not a dependency of the core package:
# JWSTNIRSpecSpectrograph.check_import_requirements raises an error if a
# reduction starts without it
try:
    from stdatamodels.jwst import datamodels
except ImportError:
    datamodels = None

class JWSTNIRSpecSpectrograph(spectrograph.Spectrograph):
    """
    Child to handle JWST NIRSpec specific code
    """
    ndet = 2
    name = 'jwst_nirspec'
    header_name = 'NIRSPEC'
    telescope = telescopes.JWSTTelescopePar()
    camera = 'NIRSPEC'
    url = 'https://jwst-docs.stsci.edu/jwst-near-infrared-spectrograph'
    pypeline = 'NIRSpecSlit'
    supported = True
    # The JWST data products used by PypeIt are listed with and without the
    # detector tag.  The longest matching extension is stripped from the file
    # names (see outputfiles.strip_raw_extension), so the NRS1 and NRS2 files
    # of the same exposure give the same output file names.
    allowed_extensions = [
        f'{det}_{product}.fits'
        for product in ['assign_wcs', 'cal', 'interpolatedflat', 'interpolatedflat_fs']
        for det in ['_nrs1', '_nrs2', '']
    ] + [
        # Other JWST files
        'msa.fits', 'rate.fits', 'rate.fits.gz', 'uncal.fits', 'uncal.fits.gz', '.fits', '.fits.gz'
    ]

    def __init__(self):
        super().__init__()
        # Full-frame science files used to measure the excess detector noise; set
        # by cache_metadata
        self._noise_excess_files = ()
        # Dither offsets of the metadata table before they are replaced by
        # the slit-specific values; set by set_slit_metadata
        self._header_dithoff = None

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

        # Detector 1, i.e. NRS1 from
        # https://jwst-docs.stsci.edu/jwst-near-infrared-spectrograph/nirspec-instrumentation/nirspec-detectors/nirspec-detector-performance
        detector_dict1 = dict(
            binning='1,1',
            det=1,
            dataext=1,
            specaxis=1,
            specflip=False,
            spatflip=False,
            # NOTE: For NIRSpec, xgap is used as the gap (in pixels, along the
            # dispersion direction) between NRS1 and NRS2 when building the
            # mosaic.  146 px is the separation between the full 2048-pixel
            # arrays (NRS1 column 2048 to NRS2 column 1) given by the CRDS FPA
            # reference file (e.g., jwst_nirspec_fpa_0011.asdf).  Excluding
            # the 4 reference columns on each side, this is the ~2.8 mm (~156
            # px) gap between responsive columns quoted by Jakobsen et al.
            # (2022, A&A, 661, A80).
            xgap=146.,
            ygap=0.,
            ysize=1.,
            # Spatial-direction (along-slit) platescale: 105 mas/pixel
            # (Jakobsen et al. 2022). The platescale in the dispersion
            # direction is 103 mas/pixel.
            platescale=0.105,
            darkcurr=33.12,  # e-/pixel/hour  (=0.0092 e-/pixel/s)
            saturation=55100.,
            nonlinear=0.95,  # need to look up and update
            mincounts=-1e10,
            numamplifiers=1,
            gain=np.atleast_1d(0.996),
            ronoise=np.atleast_1d(5.17),
            datasec=np.atleast_1d('[:,:]'),
            oscansec=None
        )

        # Detector 2
        detector_dict2 = detector_dict1.copy()
        detector_dict2.update(dict(
            det=2,
            dataext=1,
            darkcurr=20.52,  # e-/pixel/hour,  (=0.0057 e-/pixel/s)
            saturation=60400.,
            gain=np.atleast_1d(1.137),
            ronoise=np.atleast_1d(6.60),
        ))
        detector_dicts = [detector_dict1, detector_dict2]
        return detector_container.DetectorContainer(**detector_dicts[det-1])

    def get_mosaic_par(self, mosaic, hdu=None, msc_ord=0):
        """
        Return a placeholder :class:`~pypeit.images.mosaic.Mosaic` object for
        the NRS1+NRS2 detector pair.

        Because the correct mosaic geometry depends on the per-slit bounding
        boxes (available only after reading the data), this method returns a
        :class:`~pypeit.images.mosaic.Mosaic` with **placeholder** shifts and
        transforms computed from a fixed ``(2048, 2048)`` detector shape.
        The placeholder is sufficient to bootstrap the ``RawImage`` and
        calibration pipelines; the actual geometry is overwritten in-place by
        :func:`set_slit_mosaic` once the slit extents are known, both for the
        science frames (see
        :func:`~pypeit.images.rawimage.NIRSpecRawImage.process`) and for the
        calibration images (see
        :func:`~pypeit.calibrations.NIRSpecSlitCalibrations._build_calibimage`).

        Args:
            mosaic (:obj:`tuple`):
                Tuple of detector numbers used to construct the mosaic.  Must
                be one among the list of possible mosaics as hard-coded by the
                :func:`allowed_mosaics` function.
            hdu (`astropy.io.fits.HDUList`_, optional):
                The open fits file with the raw image of interest.  If not
                provided, frame-dependent detector parameters are set to a
                default.  BEWARE: If ``hdu`` is not provided, the binning is
                assumed to be ``1,1``, which will cause faults if applied to
                binned images!
            msc_ord (:obj:`int`, optional):
                Order of the interpolation used to construct the mosaic.

        Returns:
            :class:`~pypeit.images.mosaic.Mosaic`: Placeholder mosaic object
            whose ``shape``, ``shift``, and ``tform`` attributes will be
            overwritten with the true geometry at processing time.
        """

        # Validate the entered (list of) detector(s)
        nimg, _ = self.validate_det(mosaic)

        # Index of mosaic in list of allowed detector combinations
        mosaic_id = self.allowed_mosaics.index(mosaic)+1

        # Get the detectors
        detectors = np.array([self.get_detector_par(det, hdu=hdu) for det in mosaic])

        expected_shape = (2048, 2048)
        shift = [(0.0, 0.0), (0, 2048.)]
        rotation = np.array([0., 0.])

        # The binning and process image shape must be the same for all images in
        # the mosaic
        binning = tuple(int(b) for b in detectors[0].binning.split(','))
        shape = tuple(n // b for n, b in zip(expected_shape, binning))

        msc_sft = [None]*nimg
        msc_rot = [None]*nimg
        msc_tfm = [None]*nimg
        for i, d in enumerate([det-1 for det in mosaic]):
            msc_sft[i] = shift[d]
            msc_rot[i] = rotation[d]
            # binning is here in the PypeIt convention of (binspec, binspat), but
            # the mosaic transformations occur in the raw data frame, which has
            # spatial in y and spectral in x
            msc_tfm[i] = build_image_mosaic_transform(
                shape, msc_sft[i], rotation=msc_rot[i], binning=tuple(reversed(binning))
            )

        # The shape and shifts are placeholders: the mosaic geometry depends on
        # the slit, and it is recomputed for each slit from the slit cutouts by
        # set_slit_mosaic.
        return Mosaic(
            mosaic_id, detectors, shape, np.array(msc_sft), np.array(msc_rot), np.array(msc_tfm),
            msc_ord
        )

    def set_slit_mosaic(self, mosaic, shapes, slit_slices):
        """
        Set the geometry of the NRS1+NRS2 mosaic of a slit.

        The two detectors are stacked along the spectral direction, separated
        by the detector gap (the ``xgap`` detector parameter), and they are
        offset along the spatial direction by the offset between the slit
        cutouts on the two detectors (see
        :func:`~pypeit.calibrations.NIRSpecSlitCalibrations.get_slit_slices`).
        Because this offset depends on the slit, the mosaic geometry returned
        by :func:`get_mosaic_par` is a placeholder, replaced by this method
        for each slit.

        Parameters
        ----------
        mosaic : :class:`~pypeit.images.mosaic.Mosaic`
            The mosaic of the two detectors; its ``shape``, ``shift``, and
            ``tform`` are updated in place.
        shapes : :obj:`list`
            The shapes of the PypeIt-oriented images of the slit on the two
            detectors.
        slit_slices : :obj:`list`
            The ``(spat_start, spat_end, spec_start, spec_end)`` bounding box
            of the slit on each detector.
        """
        spat_offset = slit_slices[1][2] - slit_slices[0][2]
        detector_gap = int(mosaic.detectors[0]['xgap'])
        spec_shift = float(shapes[0][0] + detector_gap)
        shape = (
            shapes[0][0] + shapes[1][0] + detector_gap,
            max(shapes[0][1], shapes[1][1]) + abs(spat_offset)
        )
        # The detector that starts at the smaller spatial value is not shifted
        # along the spatial direction
        shift = [(float(spat_offset), 0.), (0., spec_shift)] if spat_offset >= 0 \
                    else [(0., 0.), (float(-spat_offset), spec_shift)]
        mosaic.shape = shape
        mosaic.shift = np.array(shift)
        mosaic.tform = np.array(
            [build_image_mosaic_transform(shape, s, rotation=0., binning=(1, 1)) for s in shift]
        )

    @classmethod
    def default_pypeit_par(cls):
        """
        Return the default parameters to use for this instrument.

        Returns:
            :class:`~pypeit.par.pypeitpar.PypeItPar`: Parameters required by
            all of PypeIt methods.
        """
        par = super().default_pypeit_par()

        turn_off = dict(
            use_illumflat=False, use_biasimage=False, use_overscan=False, use_darkimage=False,
            subtract_scattlight=False, spat_flexure_correct=False, use_pixelflat=True,
            use_specillum=False, apply_gain=False, trim=True
        )
        par.reset_all_processimages_par(**turn_off)

        # By default, use both detectors: the detector of each slit is
        # determined by where the slit falls, and the slits that fall on both
        # detectors are reduced on their mosaic (see reduction_slits).  It must
        # be set (not None) because the slits are usually selected with
        # maskIDs, which requires detnum.
        par['rdx']['detnum'] = [(1,2)]

        # Reduce
        par['reduce']['trim_edge'] = [1,1]

        # Object finding
        par['reduce']['findobj']['find_trim_edge'] = [1,1]
        par['reduce']['findobj']['maxnumber_sci'] = 2
        par['reduce']['findobj']['snr_thresh'] = 10.0
        par['reduce']['findobj']['trace_npoly'] = 5
        par['reduce']['findobj']['find_fwhm'] = 2.0

        # Sky-subtraction
        par['reduce']['skysub']['bspline_spacing'] = 5.0 # JWST sky is smooth
        par['reduce']['skysub']['max_mask_frac'] = 0.95
        par['reduce']['skysub']['mask_by_boxcar'] = True
        par['reduce']['skysub']['sky_sigrej'] = 4.0

        # Extraction
        par['reduce']['extraction']['model_full_slit'] = True
        par['reduce']['extraction']['sn_gauss'] = 5.0
        par['reduce']['extraction']['boxcar_radius'] = 0.2 # extent in calwebb is 0.55" source and on NIRSpec website
        par['reduce']['extraction']['use_2dmodel_mask'] = False # Don't use 2d mask in local skysub

        # Add the detector noise missing from VAR_RNOISE, measured on the
        # pixels without signal of the full-frame science images; see
        # NIRSpecRawImage.estimate_readnoise.
        par['scienceframe']['process']['empirical_rn'] = True

        # Cosmic ray rejection parameters for science frames
        par['scienceframe']['process']['sigclip'] = 5.0
        par['scienceframe']['process']['objlim'] = 2.0
        par['scienceframe']['process']['mask_cr'] = False # Turn off for now since we coadd.

        # identify science frames
        par['scienceframe']['exprng'] = [0.1, None]

        # Slit edges, traced in the footprint of each slit (see
        # NIRSpecSlitEdgeTraceSet).  The slit images are cutouts with only a
        # few pixels around the slit, so the edges must not be kept away from
        # the edges of the image; the slits are short and smoothly curved; and
        # a slit can have no edges along a large fraction of its spectral
        # extent (e.g., in the gap between the detectors of a mosaic).
        par['calibrations']['slitedges']['det_buffer'] = 0
        par['calibrations']['slitedges']['fit_order'] = 2
        par['calibrations']['slitedges']['fit_min_spec_length'] = 0.1

        # Skip reference frame correction for now.
        par['calibrations']['wavelengths']['refframe'] = 'observed'
        # Skip flexure correction.
        par['flexure']['spec_method'] = 'skip'

        return par

    def init_meta(self):
        """
        Define how metadata are derived from the spectrograph files.

        That is, this associates the ``PypeIt``-specific metadata keywords
        with the instrument-specific header cards using :attr:`meta`.
        """
        self.meta = {}
        # Required (core)
        self.meta['ra'] = dict(ext=0, card='TARG_RA')
        self.meta['dec'] = dict(ext=0, card='TARG_DEC')
        self.meta['target'] = dict(ext=0, card=None, compound=True)
        self.meta['mode'] = dict(ext=0, card='EXP_TYPE')
        self.meta['decker'] = dict(ext=0, card='APERNAME')

        self.meta['binning'] = dict(ext=0, card=None, default='1,1')
        self.meta['mjd'] = dict(ext=0, card='EXPMID')
        self.meta['exptime'] = dict(ext=0, card='EFFEXPTM')
        self.meta['airmass'] = dict(ext=0, card=None, compound=True)

        # Extras for config and frametyping
        self.meta['dispname'] = dict(ext=0, card='GRATING')
        self.meta['filter1'] = dict(ext=0, card='FILTER')
        self.meta['idname'] = dict(ext=0, card=None, compound=True)
        self.meta['dithpat'] = dict(ext=0, card=None, compound=True)
        self.meta['dithpos'] = dict(ext=0, card=None, compound=True)
        self.meta['dithoff'] = dict(ext=0, card=None, compound=True)

        self.meta['instrument'] = dict(ext=0, card='INSTRUME')

        # Extras for pypeit file
        self.meta['dateobs'] = dict(card=None, compound=True)
        self.meta['pid'] = dict(ext=0, card='PROGRAM')
        self.meta['obsnum'] = dict(ext=0, card='OBSERVTN')
        self.meta['visitnum'] = dict(ext=0, card='VISIT')
        self.meta['groupnum'] = dict(card=None, compound=True)
        self.meta['expnum'] = dict(card=None, compound=True)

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
            return 0.

        # The dither information is stored in all frame types, but we want it
        # only for science frames
        if (
            meta_key in ['dithpos', 'dithoff', 'dithpat']
            and self.get_meta_value(headarr, 'idname') not in [None, 'science']
        ):
            return 0 if meta_key == 'dithoff' else None

        if meta_key == 'dithpos':
            return headarr[0].get('PATT_NUM')

        if meta_key == 'dithoff':
            # The PypeIt output files (e.g., spec2d) record the dither offset
            # of the reduced slit, measured from the center of the slit (see
            # get_slit_dithoff); use it if available.
            if headarr[0].get('DITHOFF') is not None:
                return headarr[0]['DITHOFF']
            # YOFFSET is the offset (arcsec) along the slit in the SI ideal
            # frame, measured from the reference point of the aperture.  A
            # positive YOFFSET moves the trace to *larger* spatial pixels in
            # the PypeIt image, which is opposite to the sign convention
            # adopted by PypeIt for ``dithoff`` (e.g., used by coadd2d when
            # offsets='header'), so we flip the sign here.
            yoffset = headarr[0].get('YOFFSET')
            return 0.0 if yoffset is None else -round(yoffset, 3) + 0.0

        if meta_key == 'dithpat':
            exp_type = headarr[0].get('EXP_TYPE')
            if exp_type == 'NRS_MSASPEC':
                return headarr[0].get('NOD_TYPE')
            if exp_type == 'NRS_FIXEDSLIT':
                return headarr[0].get('PATTTYPE')
            log.warning(f'Cannot determine dithering pattern for EXP_TYPE={exp_type}.')
            return None

        if meta_key == 'target':
            # The target name is in TARGNAME; if it is missing or empty, use
            # the name given in the proposal, TARGPROP
            targname = headarr[0].get('TARGNAME')
            return headarr[0].get('TARGPROP') if targname is None or len(targname.strip()) == 0 \
                else targname

        if meta_key == 'idname':
            fname = headarr[0].get('FILENAME')
            if fname is None:
                log.warning('Cannot determine idname from header. Setting to None.')
                return None
            if '_assign_wcs' in fname:
                return 'science'
            if '_interpolatedflat' in fname:
                return 'interpolatedflat'
            if '_cal' in fname:
                return 'calib'
            return None

        if meta_key == 'dateobs':
            expmid = headarr[0].get('EXPMID')
            return None if expmid is None else Time(expmid, format='mjd').isot

        if meta_key == 'groupnum':
            visitgrp = headarr[0].get('VISITGRP')
            return None if visitgrp is None \
                else f"{visitgrp}{headarr[0].get('SEQ_ID')}{headarr[0].get('ACT_ID')}"

        if meta_key == 'expnum':
            exposure = headarr[0].get('EXPOSURE')
            return None if exposure is None else f'{int(exposure):05d}'

        raise PypeItError(f'Not ready for this compound meta: {meta_key}.')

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
        return ['dispname', 'filter1', 'decker', 'target']

    def get_comb_group(self, fitstbl):
        """
        Automatically assign combination groups by grouping the files of the
        same exposure (see :func:`exposure_id`).

        This method is used in
        :func:`~pypeit.metadata.PypeItMetaData.set_combination_groups`, and
        directly modifies the ``comb_id`` and ``calib`` columns in the provided
        table.

        Specifically, for JWST NIRSpec each physical exposure produces two raw
        files — one per detector (``_nrs1`` / ``_nrs2``), with the same
        exposure ID (see :func:`exposure_id`).  This method:

        1. Assigns the same ``calib`` value to every file of the same exposure
           (i.e., NRS1 and NRS2 of the same exposure are placed in the same
           calibration group).  The calibration groups are
           therefore per exposure, not per slit: all the slits of an exposure
           are reduced within its calibration group.  A sequential integer
           counter (1-based) is used so that different exposures get different
           ``calib`` values.  Frames whose ``frametype`` is ``'None'`` are
           excluded from this assignment and their ``calib`` value is left
           unchanged (usually ``'0'``).  The calibration groups are the bits of
           a 64-bit integer (see
           :func:`~pypeit.metadata.PypeItMetaData.set_calibration_groups`), so
           the counter is capped at 64 minus the number of groups used by the
           untyped frames; if there are more exposures, a warning is
           issued and the exposures beyond the cap share the last calib
           group.

        2. Assigns the same ``comb_id`` to the science frames of the same
           exposure, and — independently — to the standard frames of the same
           exposure.  This ensures both detector files of the same science (or
           standard) exposure are combined together.

        Args:
            fitstbl (`astropy.table.Table`_):
                The table with the metadata for all the frames.

        Returns:
            `astropy.table.Table`_: modified fitstbl.
        """
        # The _nrs1 and _nrs2 files of the same exposure have the same ID
        basenames = np.array([exposure_id(f) for f in fitstbl['filename']])
        unique_basenames = np.unique(basenames)

        # Flag rows whose frametype is 'None' (i.e. unclassified frames).
        # Their calib value is left at '0' and they are excluded from the
        # counter-based grouping below.
        has_frametype = np.array([ft != 'None' for ft in fitstbl['frametype']])

        # 1. Files of the same exposure get the same calib value.
        #    Frames with frametype 'None' are skipped (their calib stays '0').
        #    The calib counter is 1-based and is capped so that there are at
        #    most 64 calibration groups.
        if 'calib' in fitstbl.keys():
            # The groups of the untyped frames (usually '0') count against the
            # maximum of 64
            untyped = {
                c for calib in fitstbl['calib'][np.logical_not(has_frametype)]
                for c in str(calib).split(',')
            } - {'all', 'None'}
            max_calib = 64 - len(untyped)
            calib_counter = 0
            capped = False
            for basename in unique_basenames:
                same_basename = (basenames == basename) & has_frametype
                if not np.any(same_basename):
                    continue
                if calib_counter < max_calib:
                    calib_counter += 1
                elif not capped:
                    log.warning(
                        f'Number of unique calib groups exceeded the maximum of 64. '
                        f'Therefore the calib group counter was capped at {max_calib}. '
                        f'Consider splitting your dataset into smaller subsets.'
                    )
                    capped = True
                fitstbl['calib'][same_basename] = str(calib_counter)

        # 2. Science frames and standard frames are handled separately.
        #    Within each frame type, files of the same exposure are
        #    assigned the same comb_id (the minimum value already set for that
        #    group, which keeps the IDs globally unique across groups).
        for frame_type in ['science', 'standard']:
            same_ftype = np.array([frame_type in _tab for _tab in fitstbl['frametype']])
            if not np.any(same_ftype):
                continue
            for basename in unique_basenames:
                in_group = same_ftype & (basenames == basename)
                if not np.any(in_group):
                    continue
                # Use the smallest existing comb_id in the group as the
                # representative value for all files sharing this basename.
                rep_comb_id = np.min(fitstbl['comb_id'][in_group])
                fitstbl['comb_id'][in_group] = rep_comb_id


        return fitstbl

    def pypeit_file_keys(self):
        """
        Define the list of keys to be output into a standard ``PypeIt`` file.

        Returns:
            :obj:`list`: The list of keywords in the relevant
            :class:`~pypeit.metadata.PypeItMetaData` instance to print to the
            :ref:`pypeit_file`.
        """
        pypeit_keys = super().pypeit_file_keys()
        pypeit_keys.remove('airmass')
        pypeit_keys.remove('binning')
        return pypeit_keys + [
            'pid', 'obsnum', 'visitnum', 'groupnum', 'expnum', 'dateobs', 'dithpat', 'dithpos',
            'dithoff'
        ]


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

        if ftype == 'science':
            return good_exp & (fitstbl['idname'] == 'science')
        if ftype in ['pixelflat', 'trace']:
            return good_exp & (fitstbl['idname'] == 'interpolatedflat')
        if ftype in ['arc', 'tilt']:
            return good_exp & (fitstbl['idname'] == 'calib')
        log.debug('Cannot determine if frames are of type {0}.'.format(ftype))
        return np.zeros(len(fitstbl), dtype=bool)



    @property
    def allowed_mosaics(self):
        """
        Return the list of allowed detector mosaics.

        JWST/NIRSpec only allows for mosaicing the NRS1 and NRS2 detectors.

        Returns:
            :obj:`list`: List of tuples, where each tuple provides the 1-indexed
            detector numbers that can be combined into a mosaic and processed by
            ``PypeIt``.
        """
        return [(1,2)]

    @property
    def default_mosaic(self):
        return self.allowed_mosaics[0]
    
    def get_rawimage(self, raw_file, det, keys='SCI'):
        """
        Read raw images and generate a few other bits and pieces
        that are key for image processing.

        This reads either the full-frame JWST images (e.g., the
        ``_assign_wcs.fits`` science frames) or, when ``keys`` selects the
        ``SCI`` extension of a slit (see
        :func:`~pypeit.calibrations.NIRSpecSlitCalibrations._build_calibimage`),
        the cutout of a single slit in the JWST ``_cal.fits`` or
        ``_interpolatedflat.fits`` files.  In the latter case, the slit is
        identified by the ``SLTNAME`` keyword of the HDU header, and the
        nominal platescale of the returned detector(s) (and mosaic) is
        replaced by the along-slit platescale of that slit, computed from
        the slit GWCS (see :func:`get_slit_platescale`).  For full-frame
        images, the slit is not known here, and the nominal platescale is
        returned; the platescale of the slit is then set by
        :func:`~pypeit.images.rawimage.NIRSpecRawImage.process`.

        Parameters
        ----------
        raw_file : :obj:`str` or :obj:`list` of :obj:`str`
            File(s) to read
        det : :obj:`int`, :obj:`tuple`
            1-indexed detector or tuple of detectors (for a mosaic) to read
        keys : :obj:`str`, :obj:`int`, :obj:`tuple`, :obj:`list`, optional
            The HDU to read from each file.  A single key is used for all
            the files; a list must provide one key per file.  If None, the
            ``SCI`` extension is read.  A key can be an extension name or
            number, or a ``(name, ver)`` tuple, where ``ver`` is the
            ``EXTVER`` of the HDU, used to select the extension of a slit in
            the ``_cal.fits`` and ``_interpolatedflat.fits`` files.  For
            example:

                - ``keys='DQ'``: the ``DQ`` extension of each file (e.g., of
                  the full-frame ``_assign_wcs.fits`` images);
                - ``keys=1``: the first extension of each file;
                - ``keys=('WAVELENGTH', 3)``: the ``WAVELENGTH`` extension
                  with ``EXTVER = 3`` in each file, i.e., the wavelength map
                  of the slit stored in the third set of slit extensions;
                - ``keys=[('SCI', 3), ('SCI', 5)]``: for two files (e.g., the
                  NRS1 and NRS2 ``_cal.fits`` files of a slit that falls on
                  both detectors), the ``SCI`` extension with ``EXTVER = 3``
                  in the first file and ``EXTVER = 5`` in the second, since
                  the same slit can have a different ``EXTVER`` in each
                  file.

        Returns
        -------
        detector_par : DetectorContainer or Mosaic
            Detector (or mosaic) metadata parameters; see
            :class:`~pypeit.images.detector_container.DetectorContainer` and
            :class:`~pypeit.images.mosaic.Mosaic`.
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

        raw_files = np.atleast_1d(raw_file)

        file_list = [
            str(utils.find_single_file(f'{rfile}*', required=True)) for rfile in raw_files
        ]
        for fil in file_list:
             # Check extension
            self._check_extensions(fil)
        # Read
        log.info('Reading JWST/NIRSpec file(s): \n' + '\n'.join(file_list))

        # get hdul, headarr, and exptime (we use one of the frames to get this info,
        # since they should all be the same for the frames in a mosaic)
        hdul = fits.open(file_list[0])
        headarr = self.get_headarr(hdul)
        # Exposure time (used by RawImage)
        exptime = self.get_meta_value(headarr, 'exptime')

        # Validate the entered (list of) detector(s)
        nimg, _det = self.validate_det(det)

        # check the `keys` values
        if keys is None:
            keys = ['SCI']*nimg
        elif isinstance(keys, (str, int, tuple)):
            keys = [keys]*nimg
        elif isinstance(keys, list):
            if len(keys) != nimg:
                raise PypeItError(
                    f'Number of keys provided ({len(keys)}) does not match the '
                    f'number of detectors ({nimg}).'
                )
        else:
            raise PypeItError(f'Invalid keys specification: {keys}')

        # check that the number of files found matches the number of detectors in the mosaic
        if nimg==2 and len(file_list) != nimg:
            raise PypeItError(
                f'Expected {nimg} files for mosaic with detectors {det}, but found '
                f'{len(file_list)} files: {file_list}'
            )

        # Grab the detector or mosaic parameters
        mosaic = None if nimg == 1 else self.get_mosaic_par(det, hdu=None)
        detectors = [self.get_detector_par(det, hdu=None)] if nimg == 1 else mosaic.detectors

        # When reading the cutout of a single slit from the JWST _cal.fits
        # files, use the along-slit platescale of that slit.  For the
        # full-frame science images, the slit is not known here, and the
        # platescale is updated by NIRSpecRawImage.process.
        slit_name = hdul[keys[0]].header.get('SLTNAME')
        if slit_name is not None:
            platescale = self.get_slit_platescale(file_list, slit_name)
            if platescale is not None:
                for d in (detectors if mosaic is None else [*detectors, mosaic]):
                    d.platescale = platescale

        # Read the image(s)
        raw_img = [None]*nimg
        rawdatasec_img = [None]*nimg
        oscansec_img = [None]*nimg
        for i in range(nimg):
            indx = np.where([f'nrs{detectors[i].det}' in n for n in file_list])[0]
            if len(indx) == 0:
                raise PypeItError(
                    f'Could not find file for detector nrs{detectors[i].det} in '
                    f'mosaic with detectors {det}.'
                )
            _hdu = io.fits_open(
                file_list[indx[0]], ignore_missing_end=True, output_verify='ignore',
                ignore_blank=True
            )
            # Raw image
            _img = _hdu[keys[i]].data.astype(float)
            nofinite = np.logical_not(np.isfinite(_img))
            _img[nofinite] = 0.0
            raw_img[i] = _img
            rawdatasec_img[i] = np.zeros_like(raw_img[i], dtype=int) + int(detectors[i].det)
            oscansec_img[i] = np.zeros_like(raw_img[i], dtype=int)

        if nimg == 1:
            return detectors[0], raw_img[0], hdul, exptime, rawdatasec_img[0], oscansec_img[0]

        # For mosaics, stack into a uniform 3-D array when all shapes match,
        # or into a 1-D object array when NRS1 and NRS2 have different shapes.
        shapes = [img.shape for img in raw_img]
        if len(set(shapes)) == 1:
            return mosaic, np.array(raw_img), hdul, exptime, \
                   np.array(rawdatasec_img), np.array(oscansec_img)

        # Different shapes: pack into 1-D object arrays so RawImage.__init__
        # can still determine nimg from rawimage.shape[0].
        raw_img_arr = np.empty(nimg, dtype=object)
        rawdatasec_arr = np.empty(nimg, dtype=object)
        oscansec_arr = np.empty(nimg, dtype=object)
        for i in range(nimg):
            raw_img_arr[i] = raw_img[i]
            rawdatasec_arr[i] = rawdatasec_img[i]
            oscansec_arr[i] = oscansec_img[i]
        return mosaic, raw_img_arr, hdul, exptime, rawdatasec_arr, oscansec_arr

    def check_import_requirements(self):
        """
        Check that the packages needed to reduce NIRSpec data are installed.

        The ``stdatamodels`` package is used to read the slit GWCS stored in
        the JWST ``_cal.fits`` files (see :func:`get_slit_platescale` and
        :func:`get_slit_dithoff`).  It is not a dependency of the core PypeIt
        package.

        Raises:
            PypeItError:
                Raised if ``stdatamodels`` is not installed.
        """
        if datamodels is None:
            raise PypeItError(
                'The stdatamodels package is required to reduce JWST data.  Install '
                'it with: pip install "pypeit[jwst_reduce]" (or "pypeit[jwst]", '
                'which also includes the JWST pipeline).'
            )

    def cache_metadata(self, fitstbl):
        """
        Record the full-frame science files (``_assign_wcs.fits``) listed in
        the metadata table, used to measure the excess detector noise of each
        exposure (see :func:`get_noise_excess`).

        Overrides the base
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.cache_metadata`
        no-op.  Only the file names are recorded; the measurement is done
        lazily, when the excess detector noise of an exposure is first needed.

        Parameters
        ----------
        fitstbl : :class:`~pypeit.metadata.PypeItMetaData`
            The class holding the metadata for all the frames.
        """
        files = fitstbl.frame_paths(np.ones(len(fitstbl['filename']), dtype=bool))
        self._noise_excess_files = tuple(
            sorted(str(Path(f).resolve()) for f in files if f.endswith('_assign_wcs.fits'))
        )

    def get_noise_excess(self, raw_file):
        """
        Return the readnoise missing from the JWST ``VAR_RNOISE`` array of an
        exposure.

        The excess detector noise is measured on the differences of the
        exposures with the same configuration (see :func:`group_exposures` and
        :func:`measure_noise_excess`) among the files recorded by
        :func:`cache_metadata`, i.e., the files listed in the PypeIt file.  The
        measurement is done once for each group of exposures and cached.

        Parameters
        ----------
        raw_file : :obj:`str`, `Path`_
            JWST ``_assign_wcs.fits`` file.

        Returns
        -------
        :obj:`float`
            The excess detector noise in DN/s, or None if it cannot be measured
            (e.g., if no other exposure with the same configuration is
            listed in the PypeIt file).
        """
        raw_file = str(Path(raw_file).resolve())
        for group in _cached_groups(self._noise_excess_files):
            if raw_file in group:
                return None if len(group) < 2 else _cached_noise_excess(group)
        return None

    def group_rawfiles(self, raw_files, det=1):
        """
        Group raw files. This can be useful for mosaic reductions, when
        the detectors that need to be mosaiced are in different files.
        This is spectrograph-specific, and it is not defined for all
        spectrographs. The use of this method is not restricted to
        mosaics, but it is expected to be most useful for that.

        Args:
            raw_files (:obj:`list`):
                List of raw files to group.
            det (:obj:`int`, :obj:`tuple`):
                The single detector or set of detectors in a mosaic to process.
        Returns:
            :obj:`list`: List or List of lists of raw files.
                For a non-mosaic reduction, the list would simply be a list of
                individual raw files that match the provided detector. For a
                mosaic reduction, the list would be a list of sublists, where
                the files in each sublist are grouped together for processing.
        """

        if det in [1,2]:
            detname = f'nrs{det}'
            # select only the files that have detname in their name
            return [f for f in raw_files if detname in Path(f).name.lower()]
        if det in self.allowed_mosaics:
            grouped_files = {}
            # group the files of the same exposure and different detectors
            for _file in raw_files:
                key = exposure_id(_file)
                if key not in grouped_files:
                    grouped_files[key] = []
                grouped_files[key].append(_file)
            # A slit that falls on both detectors needs the NRS1 and NRS2 files
            # of each exposure
            for files in grouped_files.values():
                if len(files) != 2:
                    raise PypeItError(
                        'A slit that falls on both NIRSpec detectors needs the NRS1 and NRS2 '
                        'files of each exposure, but found: '
                        + ', '.join([Path(f).name for f in files])
                        + '.  To reduce the slits on a single detector, set detnum or list only '
                        'the files of that detector.'
                    )
            return list(grouped_files.values())
        else:
            log.warning(f'Detector {det} not supported.')
            return raw_files
        

    def get_slit_platescale(self, cal_files, slit_name):
        """
        Compute the along-slit (spatial) platescale of a single NIRSpec slit
        from the GWCS stored in the JWST calibrated (``_cal.fits``) files.

        The NIRSpec platescale is not uniform: it ranges from ~0.103 to ~0.108
        arcsec/pixel across the MSA (depending on quadrant and shutter row)
        and is ~0.1053 arcsec/pixel for the fixed slits.  This method uses
        :func:`slit_platescale_from_gwcs` to measure it for the requested slit.
        When the slit falls on both detectors, the mean of the values
        measured on each detector is returned.

        The platescale is used to replace the nominal one for the
        calibration images of the slit (see :func:`get_rawimage`) and for the
        science frames (see
        :func:`~pypeit.calibrations.NIRSpecSlitCalibrations.get_slit_slices`
        and :func:`~pypeit.images.rawimage.NIRSpecRawImage.process`).

        Reading the GWCS requires the ``stdatamodels`` package (see
        :func:`check_import_requirements`).  If the GWCS cannot be evaluated,
        this method returns None and the nominal platescale from
        :func:`get_detector_par` is used instead, which can be off by up to ~3%
        for MSA slits.

        Args:
            cal_files (:obj:`str`, `Path`_, :obj:`list`):
                One or more JWST ``_cal.fits`` files (e.g., one per detector
                for a mosaic) that include the slit.
            slit_name (:obj:`str`):
                Name of the slit (the ``SLTNAME`` header keyword).

        Returns:
            :obj:`float`: The along-slit platescale in arcsec/pixel, or None
            if it could not be computed.

        """
        nominal = self.get_detector_par(1).platescale

        _cal_files = [cal_files] if isinstance(cal_files, (str, Path)) else list(cal_files)
        platescales = []
        for cal_file in _cal_files:
            try:
                platescales.append(slit_platescale_from_gwcs(cal_file, slit_name))
            except PypeItError as e:
                log.warning(
                    f'Could not compute the platescale of slit {slit_name} from the GWCS '
                    f'in {Path(cal_file).name}: {type(e).__name__}: {e}'
                )
        if len(platescales) == 0:
            log.warning(
                f'Using the nominal platescale ({nominal} arcsec/pixel) for slit '
                f'{slit_name}.'
            )
            return None

        return float(np.mean(platescales))

    def reduction_slits(self, fitstbl, calib_ID, par):
        """
        Return the slits of a calibration group, which are reduced one at a
        time, with the detector (or mosaic) on which each slit falls.

        The slits are read from the headers of the ``_cal.fits`` files of the
        calibration group (see :func:`_read_slits`), possibly restricted by the
        ``maskIDs`` parameter (see :func:`_select_slits`).  Each slit is
        reduced on the detector on which it falls.  A slit that falls on both
        detectors is reduced on their mosaic if both detectors are selected by
        the ``detnum`` parameter (the default), or on the selected detector
        otherwise; the slits that fall only on a detector that is not selected
        are skipped.  Overrides the base
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.reduction_slits`.

        Parameters
        ----------
        fitstbl : :class:`~pypeit.metadata.PypeItMetaData`
            The metadata of the frames to reduce.
        calib_ID : :obj:`str`
            The calibration group.
        par : :class:`~pypeit.par.pypeitpar.PypeItPar`
            The parameters of the reduction.

        Returns
        -------
        :obj:`list`
            List of ``(slitname, det)`` tuples, where ``det`` is 1 (NRS1), 2
            (NRS2), or ``(1, 2)`` (mosaic); empty if no slits are found.
        """
        cal_files = fitstbl.find_frame_files('arc', calib_ID=calib_ID)
        if len(cal_files) == 0:
            log.warning(f'No _cal.fits files found for calibration group {calib_ID}.')
            return []
        slits = self._read_slits(cal_files)
        if par['rdx']['maskIDs'] is not None:
            slits = self._select_slits(slits, par['rdx']['maskIDs'])
        # Detectors selected by the detnum parameter: single detectors or the
        # mosaic of both
        detnum = [(1, 2)] if par['rdx']['detnum'] is None else par['rdx']['detnum']
        selected = set()
        for d in (detnum if isinstance(detnum, list) else [detnum]):
            selected |= set(d) if isinstance(d, tuple) else {d}
        reduce = []
        for name, slit in slits.items():
            dets = [d for d in slit['dets'] if d in selected]
            if len(dets) > 0:
                reduce.append((name, (1, 2) if len(dets) == 2 else dets[0], slit['source'][0]))
        if len(reduce) == 0:
            log.warning(f'No slits found for calibration group {calib_ID}.')
            return []
        log.info(
            f'Found {len(reduce)} slit(s) to process (slit_name, src_name): '
            + ', '.join([f'({name}, {src})' for name, _, src in reduce])
        )
        return [(name, det) for name, det, _ in reduce]

    @staticmethod
    def _read_slits(cal_files):
        """
        Read the slits in the JWST ``_cal.fits`` files from the headers of
        their extensions.

        The extensions of each slit are identified by the ``SLTNAME`` header
        keyword, and the source in the slit by the ``SRCNAME``, ``SOURCEID``,
        and ``SRCALIAS`` keywords (of the first extension found).  The detector
        of each file is taken from its name (``nrs1`` or ``nrs2``) or, failing
        that, from the ``DETECTOR`` keyword of its primary header.  The slits
        in files of an unknown detector are skipped, with a warning.

        Parameters
        ----------
        cal_files : :obj:`list`
            The ``_cal.fits`` files.

        Returns
        -------
        :obj:`dict`
            The slits, sorted by name.  Each value is a dictionary with the
            sorted list of the detectors on which the slit falls (``'dets'``; 1
            for NRS1 and 2 for NRS2) and the ``(name, id, alias)`` of its
            source (``'source'``).
        """
        slits = {}
        for cal_file in cal_files:
            with fits.open(cal_file) as hdul:
                fname = Path(cal_file).name.lower()
                detector = 'NRS1' if 'nrs1' in fname else 'NRS2' if 'nrs2' in fname \
                    else hdul[0].header.get('DETECTOR', '').upper()
                det = {'NRS1': 1, 'NRS2': 2}.get(detector)
                if det is None:
                    log.warning(
                        f'Unknown detector for {Path(cal_file).name}; its slits are skipped.'
                    )
                    continue
                for hdu in hdul:
                    name = hdu.header.get('SLTNAME')
                    if name is None:
                        continue
                    if name not in slits:
                        source = (
                            hdu.header.get('SRCNAME', ''), hdu.header.get('SOURCEID', -1),
                            hdu.header.get('SRCALIAS', '')
                        )
                        slits[name] = dict(dets=[], source=source)
                    if det not in slits[name]['dets']:
                        slits[name]['dets'] = sorted(slits[name]['dets'] + [det])
        return dict(sorted(slits.items()))

    @staticmethod
    def _select_slits(slits, maskIDs):
        """
        Select the slits that match the ``maskIDs`` parameter, by slit name,
        source ID, or source alias.

        The mask IDs that match no slit are reported with a warning.

        Parameters
        ----------
        slits : :obj:`dict`
            The slits, as returned by :func:`_read_slits`.
        maskIDs : :obj:`list`
            The slit names, source IDs, or source aliases to select.

        Returns
        -------
        :obj:`dict`
            The selected slits, in the same format as ``slits``.
        """
        maskIDs = [str(m).strip() for m in maskIDs]
        ids = {
            name: {str(name).strip(), str(slit['source'][1]), str(slit['source'][2])}
            for name, slit in slits.items()
        }
        selected = {
            name: slit for name, slit in slits.items() if len(ids[name] & set(maskIDs)) > 0
        }
        found = set().union(*[ids[name] for name in selected])
        missing = [m for m in maskIDs if m not in found]
        if len(missing) > 0:
            log.warning(
                f'The following maskIDs were not found: {", ".join(missing)}.  Processing will '
                'continue on the available slits and sources.'
            )
        return selected

    def set_slit_metadata(self, fitstbl, calib_ID, frametype, slitname):
        """
        Set the dither offsets of the frames to reduce to the values specific
        to a slit.

        The ``dithoff`` column of the metadata table is set by
        :func:`compound_meta` to the negative of the ``YOFFSET`` header
        keyword, which is measured from the reference point of the aperture
        and cannot be used to compare exposures taken in different visits.
        Before a slit is reduced, this replaces it, for the frames of the
        given type in the calibration group, with the offset of the source
        from the center of that slit (see :func:`get_slit_dithoff`), such
        that this value is recorded in the headers of the output files.  If
        the latter cannot be computed, or if ``slitname`` is None, the
        original value is used.  Overrides the base
        :func:`~pypeit.spectrographs.spectrograph.Spectrograph.set_slit_metadata`.

        Parameters
        ----------
        fitstbl : :class:`~pypeit.metadata.PypeItMetaData`
            The metadata of the frames to reduce; changed in place.
        calib_ID : :obj:`str`
            The calibration group of the frames.
        frametype : :obj:`str`
            The type of the frames to update (``'science'`` or
            ``'standard'``).
        slitname : :obj:`str`
            The name of the slit to reduce, or None to restore the original
            values.
        """
        if 'dithoff' not in fitstbl.keys():
            return
        if self._header_dithoff is None:
            # Keep the original dither offsets: they are used when the slit
            # offset cannot be computed, and to restore the table
            self._header_dithoff = fitstbl['dithoff'].copy()
        for frame in np.where(fitstbl.find_frames(frametype, calib_ID))[0]:
            slit_dithoff = None if slitname is None \
                                else self.get_slit_dithoff(fitstbl, frame, slitname)
            fitstbl['dithoff'][frame] = self._header_dithoff[frame] if slit_dithoff is None \
                                            else slit_dithoff

    def get_slit_dithoff(self, fitstbl, frame, slit_name):
        """
        Return the dither offset of a frame for a specific slit, measured
        from the center of the slit.

        The ``dithoff`` metadata of the NIRSpec frames is set by
        :func:`compound_meta` to the negative of the ``YOFFSET`` header
        keyword, which is measured from the reference point of the aperture.
        For MSA observations, this reference point is not the center of the
        slit, and it changes with the pointing, such that the offsets of
        frames taken in different visits or with different MSA
        configurations cannot be compared.  Instead, this method uses the
        position of the source in the slit (see
        :func:`slit_source_offset_from_gwcs`), which is measured from the
        center of the slit in every frame, and returns its negative, to
        follow the ``PypeIt`` sign convention for ``dithoff``.

        The position is measured using the JWST ``_cal.fits`` file(s) of the
        same exposure as the frame (i.e., with the same :func:`exposure_id`).
        When the slit falls on both detectors,
        the mean of the values measured on each detector is used.

        This requires the ``stdatamodels`` package (see
        :func:`check_import_requirements`).  If the offset cannot be computed,
        None is returned and the ``dithoff`` value in the metadata table (i.e.,
        ``-YOFFSET``) is used, which is only reliable for frames taken in the
        same visit.

        Args:
            fitstbl (:class:`~pypeit.metadata.PypeItMetaData`):
                The metadata table for the frames being reduced.
            frame (:obj:`int`):
                0-indexed row in the metadata table with the frame.
            slit_name (:obj:`str`):
                Name of the slit (the ``SLTNAME`` header keyword).

        Returns:
            :obj:`float`: The dither offset in arcsec, or None if it could
            not be computed.

        """
        fallback = (
            'Using the dither offset from the YOFFSET header keyword, which is only '
            'reliable for frames taken in the same visit.'
        )

        # The calibrated files of the same exposure
        expid = exposure_id(fitstbl.frame_paths(frame))
        cal_files = [f for f in fitstbl.find_frame_files('arc') if exposure_id(f) == expid]

        offsets = []
        for cal_file in cal_files:
            with fits.open(cal_file) as hdul:
                slit_hdr = [
                    h.header for h in hdul
                    if h.name == 'SCI'
                    and h.header.get('SLTNAME', '').strip() == str(slit_name).strip()
                ]
                if len(slit_hdr) == 0:
                    # Slit not on this detector
                    continue
                if not slit_has_source(hdul[0].header, slit_hdr[0]):
                    log.info(f'Slit {slit_name} does not include a planned source.  {fallback}')
                    return None
            try:
                offset = slit_source_offset_from_gwcs(cal_file, slit_name)
            except PypeItError as e:
                log.warning(
                    f'Could not compute the position of the source in slit {slit_name} '
                    f'from the GWCS in {Path(cal_file).name}: {type(e).__name__}: {e}'
                )
                continue
            if offset is not None:
                offsets.append(offset)

        if len(offsets) == 0:
            log.warning(
                f'Could not determine the position of the source in slit {slit_name} '
                f'for {Path(fitstbl.frame_paths(frame)).name}.  {fallback}'
            )
            return None

        dithoff = -round(float(np.mean(offsets)), 4) + 0.0
        log.info(f'Dither offset of slit {slit_name} (from the slit center): {dithoff:.4f} arcsec')
        return dithoff


def exposure_id(filename):
    """
    Return the ID of the JWST exposure of a NIRSpec file.

    The JWST file names start with the exposure ID, followed by the detector
    (e.g., ``jw01287001001_11101_00001_nrs1_cal.fits``), so the NRS1 and NRS2
    files of the same exposure, and its different data products (e.g.,
    ``_assign_wcs.fits`` and ``_cal.fits``), have the same ID.

    Args:
        filename (:obj:`str`, `Path`_):
            NIRSpec file name.

    Returns:
        :obj:`str`: The exposure ID, in lower case (e.g.,
        ``jw01287001001_11101_00001``).
    """
    return Path(filename).name.lower().split('_nrs')[0]


def slit_has_source(primary_hdr, slit_hdr):
    """
    Check if a NIRSpec slit includes the planned source, such that the source
    position recorded by the JWST pipeline (``SRCYPOS``) follows the dither
    pattern.

    For the slits that do not include a planned source (i.e., the fixed slits
    other than the one targeted by the observation, and the MSA background
    slitlets), the JWST pipeline sets ``SRCYPOS`` to 0 in all the exposures,
    regardless of the dither pattern.

    Args:
        primary_hdr (`astropy.io.fits.Header`_):
            Primary header of the JWST ``_cal.fits`` file.
        slit_hdr (`astropy.io.fits.Header`_):
            Header of the ``SCI`` extension of the slit.

    Returns:
        :obj:`bool`: True if the slit includes the planned source.
    """
    if primary_hdr.get('EXP_TYPE') == 'NRS_FIXEDSLIT':
        return str(slit_hdr.get('SLTNAME', '')).strip() \
                    == str(primary_hdr.get('FXD_SLIT', '')).strip()
    alias = str(slit_hdr.get('SRCALIAS') or '').strip().upper()
    ra, dec = slit_hdr.get('SRCRA'), slit_hdr.get('SRCDEC')
    return not alias.startswith('BKG') and ra not in (None, 0) and dec not in (None, 0)


def slit_platescale_from_gwcs(cal_file, slit_name, nsamp=15):
    """
    Measure the along-slit (spatial) platescale of a NIRSpec slit from the
    GWCS stored in a JWST calibrated (``_cal.fits``) file.

    The file is opened as a JWST datamodel with ``stdatamodels``, and all its
    slits are measured at once (see :func:`_cal_gwcs_measurements`).  The
    WCS is evaluated at ``nsamp`` positions along the spectral direction at
    the center of the slit and one pixel above it (along the slit, i.e.,
    detector +y in the JWST frame), and the median sky separation between
    the two sets of positions is returned.

    This requires the ``stdatamodels`` package (see
    :func:`JWSTNIRSpecSpectrograph.check_import_requirements`).

    Args:
        cal_file (:obj:`str`, `Path`_):
            JWST ``_cal.fits`` file.
        slit_name (:obj:`str`):
            Name of the slit (the ``SLTNAME`` header keyword).
        nsamp (:obj:`int`, optional):
            Number of positions sampled along the spectral direction.

    Returns:
        :obj:`float`: The along-slit platescale in arcsec/pixel.
    """
    return _slit_gwcs_measurements(cal_file, slit_name, nsamp)[0]


def slit_source_offset_from_gwcs(cal_file, slit_name):
    """
    Measure the position of the source along a NIRSpec slit, relative to the
    center of the slit, from the GWCS stored in a JWST calibrated
    (``_cal.fits``) file.

    The JWST pipeline records the position of the source in the slit
    (``source_ypos``, also in the ``SRCYPOS`` header keyword of the slit) in
    the ``slit_frame`` coordinate frame of the slit GWCS: in units of the slit
    length relative to the slit center for the fixed slits, and in units of
    the shutter pitch relative to the center of the shutter that contains the
    source for the MSA.  The detector -> ``slit_frame`` transform of the GWCS
    is used to find the detector rows of the source and of the center of the
    slit (the midpoint of ``slit_ymin`` and ``slit_ymax``) at the center of
    the slit in the spectral direction.  Their difference, converted to
    arcsec with the along-slit platescale (see
    :func:`slit_platescale_from_gwcs`), is returned.

    Contrary to the ``YOFFSET`` header keyword, which is measured from the
    reference point of the aperture (e.g., of the whole MSA for MSA
    observations) and therefore depends on the pointing, this offset is
    measured from the center of the slit in every exposure.  The offsets of
    different exposures can then be compared even if they were taken in
    different visits, with different pointings or MSA configurations.

    This requires the ``stdatamodels`` package; see
    :func:`slit_platescale_from_gwcs`.

    Args:
        cal_file (:obj:`str`, `Path`_):
            JWST ``_cal.fits`` file.
        slit_name (:obj:`str`):
            Name of the slit (the ``SLTNAME`` header keyword).

    Returns:
        :obj:`float`: The offset in arcsec of the source from the center of
        the slit, along the slit, which is positive when the source is at
        larger spatial pixels in the ``PypeIt`` frame.  None if the source
        position is not defined.
    """
    platescale, offset_pix = _slit_gwcs_measurements(cal_file, slit_name, 15)
    return None if offset_pix is None else offset_pix * platescale


def _slit_rows(wcs, slit_y, xpix):
    """
    Find the detector rows where the ``slit_frame`` y coordinate of a NIRSpec
    slit GWCS has the provided values.

    Args:
        wcs (`gwcs.wcs.WCS`):
            Slit GWCS.
        slit_y (array-like):
            Values of the ``slit_frame`` y coordinate.
        xpix (:obj:`float`):
            Detector column (spectral direction) at which to evaluate the
            transform.

    Returns:
        :obj:`tuple`: The detector rows and a boolean array that is True for
        the values inside the slit (the rows of the other values are not
        defined and set to 0).
    """
    _slit_y = np.atleast_1d(slit_y)
    (_, _), (y0, y1) = wcs.bounding_box.bounding_box(order='F')
    y = np.arange(y0, y1, step=0.01)
    sy = wcs.get_transform('detector', 'slit_frame')(np.full_like(y, xpix), y)[1]
    # The transform is not defined (NaN) outside the slit
    indx = np.isfinite(sy)
    y, sy = y[indx], sy[indx]
    if y.size < 2:
        return np.zeros(_slit_y.size), np.zeros(_slit_y.size, dtype=bool)
    srt = np.argsort(sy)
    inside = (_slit_y >= sy.min()) & (_slit_y <= sy.max())
    rows = np.where(inside, np.interp(_slit_y, sy[srt], y[srt]), 0.)
    return rows, inside


def _measure_slit_gwcs(wcs, slit, nsamp):
    """
    Measure the along-slit platescale of a NIRSpec slit and the position of
    its source from the slit GWCS; see :func:`slit_platescale_from_gwcs` and
    :func:`slit_source_offset_from_gwcs`.

    Args:
        wcs (`gwcs.wcs.WCS`):
            Slit GWCS.
        slit (:class:`stdatamodels.jwst.datamodels.SlitModel`):
            The slit, which provides the position of the source and the
            limits of the slit in the ``slit_frame``.
        nsamp (:obj:`int`):
            Number of positions sampled along the spectral direction to
            measure the platescale.

    Returns:
        :obj:`tuple`: The along-slit platescale in arcsec/pixel (None if the
        GWCS cannot be evaluated) and the offset of the source from the
        center of the slit in pixels (None if the source position is not
        defined).
    """
    # Platescale: sample the center of the slit, avoiding the edges of the
    # bounding box
    (x0, x1), (y0, y1) = wcs.bounding_box.bounding_box(order='F')
    x = np.linspace(x0, x1, num=nsamp + 2)[1:-1]
    y = np.full_like(x, 0.5 * (y0 + y1))
    ra0, dec0 = wcs(x, y)[:2]
    ra1, dec1 = wcs(x, y + 1)[:2]
    # Separation (arcsec) of the positions one pixel apart along the slit; it
    # is NaN where the GWCS is not defined
    sep = SkyCoord(ra0, dec0, unit='deg').separation(SkyCoord(ra1, dec1, unit='deg')).arcsec
    platescale = float(np.nanmedian(sep)) if np.any(np.isfinite(sep)) else None

    # Rows of the source and of the center of the slit
    offset_pix = None
    if slit.source_ypos is not None and slit.slit_ymin is not None \
            and slit.slit_ymax is not None:
        rows, inside = _slit_rows(
            wcs, [slit.source_ypos, 0.5 * (slit.slit_ymin + slit.slit_ymax)], 0.5 * (x0 + x1)
        )
        if np.all(inside):
            offset_pix = float(rows[0] - rows[1])
    return platescale, offset_pix


@functools.lru_cache(maxsize=64)
def _cal_gwcs_measurements(cal_file, nsamp):
    """
    Cached worker for :func:`slit_platescale_from_gwcs` and
    :func:`slit_source_offset_from_gwcs`, which measures all the slits of a
    file at once.

    The file is opened as a JWST datamodel (with ``stdatamodels``), which
    takes a few seconds for a file with many slits, so all its slits are
    measured, and the result is cached, because the slits are processed one
    at a time, for multiple calibration steps and frames, during a reduction.

    Args:
        cal_file (:obj:`str`):
            Full path to the JWST ``_cal.fits`` file.
        nsamp (:obj:`int`):
            Number of positions sampled along the spectral direction to
            measure the platescale.

    Returns:
        :obj:`dict`: The along-slit platescale in arcsec/pixel (None if the
        GWCS cannot be evaluated) and the offset of the source from the center
        of the slit in pixels (None if the source position is not defined) of
        each slit, keyed by the slit name.  If the file has no ``ASDF``
        extension (i.e., no GWCS), the value of each slit is the error message
        instead.
    """
    with fits.open(cal_file) as hdul:
        if 'ASDF' not in hdul:
            names = [h.header.get('SLTNAME', '').strip() for h in hdul if h.name == 'SCI']
            return {name: f'No ASDF extension found in {cal_file}.' for name in names}
    measurements = {}
    with datamodels.open(cal_file) as model:
        for slit in model.slits:
            name = str(slit.name).strip()
            measurements[name] = _measure_slit_gwcs(slit.meta.wcs, slit, nsamp)
            if measurements[name][0] is not None:
                log.info(
                    f'Platescale of slit {name} from the GWCS in {Path(cal_file).name}: '
                    f'{measurements[name][0]:.5f} arcsec/pixel'
                )
    return measurements


def _slit_gwcs_measurements(cal_file, slit_name, nsamp):
    """
    Return the measurements of a slit of a file; see
    :func:`_cal_gwcs_measurements`.

    Args:
        cal_file (:obj:`str`, `Path`_):
            JWST ``_cal.fits`` file.
        slit_name (:obj:`str`):
            Name of the slit (the ``SLTNAME`` header keyword).
        nsamp (:obj:`int`):
            Number of positions sampled along the spectral direction to
            measure the platescale.

    Returns:
        :obj:`tuple`: The along-slit platescale in arcsec/pixel and the
        offset of the source from the center of the slit in pixels (None if
        the source position is not defined).

    Raises:
        PypeItError:
            Raised if the slit is not in the file or its GWCS cannot be
            evaluated.
    """
    _cal_file = str(Path(cal_file).resolve())
    _slit_name = str(slit_name).strip()
    measurements = _cal_gwcs_measurements(_cal_file, int(nsamp))
    if _slit_name not in measurements:
        raise PypeItError(f'Slit {_slit_name} not found in {_cal_file}.')
    if isinstance(measurements[_slit_name], str):
        raise PypeItError(measurements[_slit_name])
    platescale, offset_pix = measurements[_slit_name]
    if platescale is None:
        raise PypeItError(f'GWCS of slit {_slit_name} in {_cal_file} could not be evaluated.')
    return platescale, offset_pix


def group_exposures(files):
    """
    Group the NIRSpec exposures that have the same configuration.

    Exposures are grouped if they share the program, observation, visit, visit
    group, sequence, and activity, the detector, the exposure type, the grating
    and filter, the readout (pattern, number of groups and integrations, and
    subarray), and the MSA configuration or fixed slit; i.e., they differ only
    by the exposure number, as the exposures of a nod or dither sequence.
    Files of other instruments are ignored.

    Args:
        files (:obj:`list`):
            List of JWST files (e.g., ``_assign_wcs.fits``).

    Returns:
        :obj:`list`: List of groups, each a list of files in the order of
        ``files``.
    """
    keys = [
        'PROGRAM', 'OBSERVTN', 'VISIT', 'VISITGRP', 'SEQ_ID', 'ACT_ID', 'DETECTOR', 'EXP_TYPE',
        'GRATING', 'FILTER', 'READPATT', 'NGROUPS', 'NINTS', 'SUBARRAY', 'MSAMETFL', 'MSAMETID',
        'FXD_SLIT'
    ]
    groups = {}
    for f in files:
        hdr = fits.getheader(f, ext=0)
        if hdr.get('INSTRUME') != 'NIRSPEC':
            continue
        groups.setdefault(tuple(hdr.get(k) for k in keys), []).append(f)
    return list(groups.values())


def measure_noise_excess(files, min_pixels=10000):
    """
    Measure the readnoise missing from the JWST ``VAR_RNOISE`` arrays of a
    group of exposures with the same configuration (see
    :func:`group_exposures`).

    ``VAR_RNOISE`` underestimates the noise of the pixels without signal,
    mostly because of the detector noise that accumulates along the ramp.  The
    excess is measured on the differences of consecutive exposures, in the
    pixels without signal in both exposures, i.e., the pixels not flagged as
    ``DO_NOT_USE``, at least 16 pixels from the detector edges, and with an
    absolute count rate, smoothed with a 15x15 boxcar, below 0.003 DN/s (see
    :func:`~pypeit.core.procimg.signal_free_pixels`): faint fixed structure in
    these pixels (e.g., light leaking through the closed MSA shutters) cancels
    in the difference, so that only the noise is measured.  For each pair, the
    excess variance of the difference is found with
    :func:`~pypeit.core.procimg.excess_variance` using the sum of the
    ``VAR_RNOISE`` arrays of the two exposures, and half of it is attributed
    to each exposure.  The excess detector noise of the group is the square
    root of the median of these values, i.e., the excess is assumed to be the
    same for all the exposures of the group.

    Args:
        files (:obj:`list`):
            JWST ``_assign_wcs.fits`` files of the exposures in the group, in
            the order of the exposures.
        min_pixels (:obj:`int`, optional):
            Minimum number of pixels without signal in both exposures needed to
            use a pair.

    Returns:
        :obj:`tuple`: The excess detector noise in DN/s (None if it cannot be
        measured) and the number of exposure pairs used.
    """
    bitmask = JWSTDQBitMask()
    excess = []
    prev = None
    for f in files:
        # Read the count rate (DN/s), DQ, and VAR_RNOISE ((DN/s)^2) of the
        # exposure; the non-finite values (flagged as DO_NOT_USE) are set to 0
        with fits.open(f) as hdu:
            rate = hdu['SCI'].data.astype(float)
            dq = hdu['DQ'].data.astype(int)
            var_rnoise = hdu['VAR_RNOISE'].data.astype(float)
        rate = np.where(np.isfinite(rate), rate, 0.)
        var_rnoise = np.where(np.isfinite(var_rnoise), var_rnoise, 0.)
        gpm = np.logical_not(bitmask.flagged(dq, flag='DO_NOT_USE')) & (var_rnoise > 0)
        # Threshold and box chosen by inspecting the data: 0.003 DN/s is ~10x the
        # noise of the 15x15-smoothed count rate, so the selection does not
        # follow the noise of the pixels, while excluding the faint light between
        # the slits; the result changes by a few percent for a factor of 2 in
        # either value.
        free = procimg.signal_free_pixels(rate, gpm, 0.003, box=15, edge=16)
        if prev is not None:
            prev_rate, prev_var_rnoise, prev_free = prev
            both = free & prev_free
            if np.sum(both) >= min_pixels:
                excess.append(
                    procimg.excess_variance(
                        (rate - prev_rate)[both], (var_rnoise + prev_var_rnoise)[both]
                    ) / 2
                )
        prev = (rate, var_rnoise, free)
    if len(excess) == 0:
        return None, 0
    return float(np.sqrt(np.median(excess))), len(excess)


@functools.lru_cache(maxsize=16)
def _cached_groups(files):
    """
    Cached call to :func:`group_exposures`, which reads the headers of all the
    files, for :func:`JWSTNIRSpecSpectrograph.get_noise_excess`.

    Args:
        files (:obj:`tuple`):
            JWST ``_assign_wcs.fits`` files.  Must be a tuple to be hashable.

    Returns:
        :obj:`tuple`: The groups of exposures, each a tuple of files.
    """
    return tuple(tuple(g) for g in group_exposures(files))


@functools.lru_cache(maxsize=256)
def _cached_noise_excess(group):
    """
    Cached call to :func:`measure_noise_excess` for
    :func:`JWSTNIRSpecSpectrograph.get_noise_excess`, so that each group of
    exposures is measured only once per reduction.

    Args:
        group (:obj:`tuple`):
            JWST ``_assign_wcs.fits`` files of the exposures in the group.

    Returns:
        :obj:`float`: The excess detector noise in DN/s, or None if it cannot
        be measured.
    """
    noise_excess, npairs = measure_noise_excess(group)
    names = ', '.join(Path(f).name for f in group)
    if noise_excess is None:
        log.warning(
            f'Too few pixels without signal to measure the excess detector noise of {names}.'
        )
    else:
        log.info(f'Excess detector noise of {names}: {noise_excess:.3g} DN/s ({npairs} pairs).')
    return noise_excess
