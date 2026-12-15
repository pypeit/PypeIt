"""
Test the JWST/NIRSpec-specific processing with synthetic data: the measurement
of the readnoise missing from the JWST ``VAR_RNOISE`` arrays, the conversion
between image counts and electrons, and the conversion to flux per pixel.
"""
import types

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from pypeit import PypeItError
from pypeit import edgetrace
from pypeit.calibrations import NIRSpecSlitCalibrations
from pypeit.core.bitmask import BitMask
from pypeit.core.mosaic import build_image_mosaic
from pypeit.images import buildimage
from pypeit.images import imagebitmask
from pypeit.images import pypeitimage
from pypeit.images import rawimage
from pypeit.par import pypeitpar
from pypeit.spectrographs import jwst_nirspec
from pypeit.spectrographs.util import load_spectrograph


def _write_rate(path, rng, structure, readnoise, excess, detector='NRS1', exposure=1):
    # A synthetic _assign_wcs.fits file: no signal, fixed structure, and noise
    # with the VAR_RNOISE readnoise plus an excess (DN/s)
    shape = (256, 256)
    var_rnoise = np.full(shape, readnoise**2, dtype=np.float32)
    sci = structure + rng.normal(scale=np.sqrt(readnoise**2 + excess**2), size=shape)
    hdr = fits.Header()
    hdr.update(
        INSTRUME='NIRSPEC', PROGRAM='01967', OBSERVTN='012', VISIT='001', VISITGRP='03',
        SEQ_ID='1', ACT_ID='02', DETECTOR=detector, EXP_TYPE='NRS_FIXEDSLIT', GRATING='G395M',
        FILTER='F290LP', READPATT='NRSIRS2RAPID', NGROUPS=45, NINTS=1, SUBARRAY='FULL',
        FXD_SLIT='S200A2', EXPOSURE=str(exposure)
    )
    fits.HDUList([
        fits.PrimaryHDU(header=hdr), fits.ImageHDU(sci.astype(np.float32), name='SCI'),
        fits.ImageHDU(np.zeros(shape, dtype=np.uint32), name='DQ'),
        fits.ImageHDU(var_rnoise, name='VAR_RNOISE')
    ]).writeto(path)


class _MetaData:
    # Stand-in for PypeItMetaData with only what cache_metadata uses
    def __init__(self, files):
        self.files = [str(f) for f in files]

    def __getitem__(self, key):
        return np.array([f.split('/')[-1] for f in self.files])

    def frame_paths(self, indx):
        return [f for f, i in zip(self.files, indx) if i]


def test_measure_noise_excess(tmp_path):
    # The excess detector noise measured on exposure differences ignores the fixed
    # structure of the pixels without signal
    rng = np.random.default_rng(seed=11)
    readnoise, excess = 0.0013, 0.002
    # Faint fixed structure, below the threshold used to select the pixels
    # without signal, with a pixel-to-pixel scatter comparable to the noise
    structure = rng.normal(scale=0.002, size=(256, 256))
    files = [tmp_path / f'jw01967012001_03102_0000{i}_nrs1_assign_wcs.fits' for i in range(1, 4)]
    for i, f in enumerate(files):
        _write_rate(f, rng, structure, readnoise, excess, exposure=i+1)
    groups = jwst_nirspec.group_exposures(files)
    assert len(groups) == 1, 'Exposures with the same configuration should be grouped together.'
    noise_excess, npairs = jwst_nirspec.measure_noise_excess(groups[0], min_pixels=1000)
    assert npairs == 2, 'The consecutive exposures of the group should be paired.'
    assert np.isclose(noise_excess, excess, rtol=0.05), \
        'The excess detector noise should be measured without the fixed structure.'


def test_get_noise_excess(tmp_path):
    # The spectrograph measures the excess detector noise of the exposures listed in
    # the metadata table, grouping them by configuration; an exposure without
    # another exposure of the same configuration is not measured
    rng = np.random.default_rng(seed=12)
    structure = np.zeros((256, 256))
    nrs1 = [tmp_path / f'jw01967012001_03102_0000{i}_nrs1_assign_wcs.fits' for i in range(1, 3)]
    for i, f in enumerate(nrs1):
        _write_rate(f, rng, structure, 0.0013, 0.002, exposure=i+1)
    nrs2 = tmp_path / 'jw01967012001_03102_00001_nrs2_assign_wcs.fits'
    _write_rate(nrs2, rng, structure, 0.0013, 0.002, detector='NRS2')
    # A file that is not a full-frame science file is not used
    other = tmp_path / 'jw01967012001_03102_00001_nrs1_cal.fits'
    other.touch()

    spec = load_spectrograph('jwst_nirspec')
    assert spec.get_noise_excess(nrs1[0]) is None, \
        'Without the metadata, the excess detector noise should not be measured.'
    spec.cache_metadata(_MetaData(nrs1 + [nrs2, other]))
    groups = jwst_nirspec.group_exposures(spec._noise_excess_files)
    assert sorted(len(g) for g in groups) == [1, 2], \
        'Exposures of different detectors should be in different groups.'
    assert np.isclose(spec.get_noise_excess(nrs1[0]), 0.002, rtol=0.05), \
        'The excess detector noise of a pair of exposures should be measured.'
    assert spec.get_noise_excess(nrs1[1]) == spec.get_noise_excess(nrs1[0]), \
        'All the exposures of a group should have the same excess detector noise.'
    assert spec.get_noise_excess(nrs2) is None, \
        'An exposure without another exposure of the same configuration should not be measured.'


def test_counts_per_electron():
    # The conversion from electrons to image counts (the count rate times
    # EFFEXPTM) uses the gain of each detector and the ramp time, (NGROUPS-1)
    # * TGROUP * NINTS, and is 1 in the gap of a mosaic
    img = rawimage.NIRSpecRawImage.__new__(rawimage.NIRSpecRawImage)
    img.headarr = [fits.Header({'NGROUPS': 11, 'TGROUP': 100., 'NINTS': 2})]
    img.detector = [
        types.SimpleNamespace(det=1, gain=np.array([1.0])),
        types.SimpleNamespace(det=2, gain=np.array([1.25]))
    ]
    img.exptime = 11 * 100. * 2
    img.nimg = 1
    img.image = np.zeros((1, 10, 20))
    img.det_img = np.zeros((1, 10, 20), dtype=int)
    img.det_img[..., :8] = 1
    img.det_img[..., 12:] = 2
    assert np.isclose(img.electrons_per_rate(1), 1.25 * 10 * 100. * 2), \
        'The electrons per unit rate should be the gain times the ramp time.'
    scale = img.counts_per_electron()
    assert np.allclose(scale[..., :8], 2200 / 2000), 'Wrong conversion for the first detector.'
    assert np.allclose(scale[..., 12:], 2200 / 2500), 'Wrong conversion for the second detector.'
    assert np.allclose(scale[..., 8:12], 1.), 'The conversion in the mosaic gap should be 1.'


def test_flux_per_pixel_scale():
    # The slits of the JWST _cal.fits files are converted to MJy per pixel:
    # surface brightnesses are multiplied by the pixel solid angle
    hdr = fits.Header({'BUNIT': 'MJy', 'PIXAR_SR': 4.8e-13})
    assert NIRSpecSlitCalibrations.flux_per_pixel_scale(hdr) == 1., \
        'A slit already in MJy should not be rescaled.'
    hdr['BUNIT'] = 'MJy/sr'
    assert NIRSpecSlitCalibrations.flux_per_pixel_scale(hdr) == 4.8e-13, \
        'A slit in MJy/sr should be multiplied by the pixel solid angle.'
    hdr['BUNIT'] = 'DN/s'
    with pytest.raises(PypeItError):
        NIRSpecSlitCalibrations.flux_per_pixel_scale(hdr)


def test_calibrations_slit_name(tmp_path):
    # The slit to calibrate is set by slit_name, without any user slit selection
    spec = load_spectrograph('jwst_nirspec')
    calibs = NIRSpecSlitCalibrations(
        None, pypeitpar.CalibrationsPar(), spec, tmp_path, '0', 0, (1,2), slit_name='S200A1'
    )
    assert calibs.slit_name == 'S200A1', 'The slit to calibrate should be stored in slit_name'
    assert calibs.user_slits is None, 'No user slit selection should be set'


def test_slit_edges(tmp_path):
    # A curved slit cut out of the JWST products: the pixels outside the slit
    # are flagged in the bad-pixel mask of the trace image
    spec = load_spectrograph('jwst_nirspec')
    nspec, nspat = 400, 60
    y = np.arange(nspec, dtype=float)
    left = 20.3 + 3e-5*(y - 200)**2
    xpix = np.arange(nspat)[None,:]
    footprint = (xpix >= np.round(left)[:,None]) & (xpix <= np.round(left + 15.4)[:,None])
    img = pypeitimage.PypeItImage(
        np.where(footprint, 100., 0.), detector=spec.get_detector_par(1), PYP_SPEC=spec.name,
        bpm=np.logical_not(footprint)
    )
    traceimg = buildimage.TraceImage.from_pypeitimage(
        img, calib_dir=tmp_path, setup='A', calib_id='1', detname='DET01', slit_name='S200A1'
    )

    par = spec.default_pypeit_par()['calibrations']['slitedges']
    edges = edgetrace.NIRSpecSlitEdgeTraceSet(traceimg, spec, par, auto=True)
    assert edges.success, 'Tracing the edges of the slit footprint should succeed'
    assert edges.is_synced, 'The left and right edges should be synchronized into a slit'
    slits = edges.get_slits()
    assert slits.nslits == 1, 'There should be one slit'
    assert slits.calib_key == 'A_1_DET01_slitS200A1', 'The slit name should be in the key'
    # The edges are on the boundary of the footprint, so the slit includes
    # (nearly) all the pixels of the footprint and (nearly) no other pixel
    inslit = slits.slit_img() >= 0
    nfoot = np.sum(footprint)
    assert np.sum(footprint & np.logical_not(inslit)) < 0.01*nfoot, \
        'The slit should include nearly all the pixels of the footprint'
    assert np.sum(np.logical_not(footprint) & inslit) < 0.01*nfoot, \
        'The slit should include nearly no pixel outside the footprint'

    # The file written by the child class is read by the base class
    edges.to_file()
    _edges = edgetrace.EdgeTraceSet.from_file(edges.get_path())
    assert _edges.get_slits().nslits == 1, 'The edges read from the file should give one slit'


def test_dither_meta_science_only():
    # The dither metadata are only set for the science frames (_assign_wcs
    # files), identified by the idname metadata
    spec = load_spectrograph('jwst_nirspec')
    hdr = fits.Header()
    hdr.update(EXP_TYPE='NRS_FIXEDSLIT', PATTTYPE='3-POINT-NOD', PATT_NUM=2, YOFFSET=0.5)

    sci = hdr.copy()
    sci['FILENAME'] = 'jw01967012001_03102_00002_nrs1_assign_wcs.fits'
    assert spec.get_meta_value([sci], 'idname') == 'science', \
        'An _assign_wcs file should be identified as a science frame.'
    assert spec.get_meta_value([sci], 'dithpos') == '2', \
        'The dither position of a science frame should be PATT_NUM.'
    assert spec.get_meta_value([sci], 'dithpat') == '3-POINT-NOD', \
        'The dither pattern of a fixed-slit science frame should be PATTTYPE.'
    assert spec.get_meta_value([sci], 'dithoff') == -0.5, \
        'The dither offset of a science frame should be the negative of YOFFSET.'

    for suffix in ['cal', 'interpolatedflat']:
        calib = hdr.copy()
        calib['FILENAME'] = f'jw01967012001_03102_00002_nrs1_{suffix}.fits'
        assert spec.get_meta_value([calib], 'dithpos') is None, \
            f'The dither position of a _{suffix} file should not be set.'
        assert spec.get_meta_value([calib], 'dithpat') is None, \
            f'The dither pattern of a _{suffix} file should not be set.'
        assert spec.get_meta_value([calib], 'dithoff') == 0., \
            f'The dither offset of a _{suffix} file should be 0.'

    # Without FILENAME, the frame type is unknown and the dither metadata are kept
    assert spec.get_meta_value([hdr], 'dithpos') == '2', \
        'Without FILENAME, the dither position should be read from the header.'


class _MockMetaData:
    # Minimal stand-in for PypeItMetaData: a dithoff column and the frames
    # selected by find_frames
    def __init__(self, dithoff, selected):
        self.table = {'dithoff': np.array(dithoff, dtype=float)}
        self.selected = np.array(selected)

    def keys(self):
        return self.table.keys()

    def __getitem__(self, key):
        return self.table[key]

    def find_frames(self, ftype, calib_ID=None):
        return self.selected


def test_reduction_slits_base():
    # By default, all the slits of the detectors selected by the parameters
    # are reduced together, and the metadata are not changed
    spec = load_spectrograph('shane_kast_blue')
    assert spec.reduction_slits(None, '0', spec.default_pypeit_par()) == [(None, None)], \
        'The base class should return a single (None, None) entry.'
    fitstbl = _MockMetaData([1., 2.], [True, True])
    spec.set_slit_metadata(fitstbl, '0', 'science', 'S200A2')
    assert np.array_equal(fitstbl['dithoff'], [1., 2.]), \
        'The base class should not change the metadata.'


def _write_cal_slits(path, detector, slits):
    # A synthetic _cal.fits file with one SCI extension per slit, identified by
    # SLTNAME, with the source in the slit
    hdus = [fits.PrimaryHDU(header=fits.Header({'DETECTOR': detector}))]
    for name, (src_id, alias) in slits.items():
        hdr = fits.Header(
            {'SLTNAME': name, 'SRCNAME': f'src_{name}', 'SOURCEID': src_id, 'SRCALIAS': alias}
        )
        hdus.append(fits.ImageHDU(data=np.zeros((2, 2)), header=hdr, name='SCI'))
    fits.HDUList(hdus).writeto(path)
    return path


def test_reduction_slits(tmp_path, caplog):
    # Slit 12 falls on both detectors, 13 only on NRS1, 14 only on NRS2; the
    # detector of the last file is unknown, so its slit is skipped
    cal_files = [
        _write_cal_slits(
            tmp_path / 'jw01_nrs1_cal.fits', 'NRS1', {'13': (1002, 'gal_b'), '12': (1001, 'gal_a')}
        ),
        _write_cal_slits(
            tmp_path / 'jw01_nrs2_cal.fits', 'NRS2', {'12': (1001, 'gal_a'), '14': (1003, 'gal_c')}
        ),
        _write_cal_slits(tmp_path / 'jw01_other_cal.fits', 'MIRIMAGE', {'15': (1004, 'gal_d')})
    ]
    fitstbl = types.SimpleNamespace(find_frame_files=lambda ftype, calib_ID=None: cal_files)
    spec = load_spectrograph('jwst_nirspec')
    par = spec.default_pypeit_par()
    assert spec.reduction_slits(fitstbl, 1, par) == [('12', (1, 2)), ('13', 1), ('14', 2)], \
        'Each slit should be reduced on the detector(s) it falls on, sorted by name'
    assert 'Unknown detector for jw01_other_cal.fits' in caplog.text, \
        'The file of an unknown detector should be reported'

    # Select by slit name, source ID, and source alias; report the IDs not found
    par['rdx']['maskIDs'] = ['13', 1003, 'gal_a', 'nope']
    assert spec.reduction_slits(fitstbl, 1, par) == [('12', (1, 2)), ('13', 1), ('14', 2)], \
        'The slits should be selected by name, source ID, or source alias'
    assert 'The following maskIDs were not found: nope.' in caplog.text, \
        'The mask IDs that match no slit should be reported'
    par['rdx']['maskIDs'] = [1003]
    assert spec.reduction_slits(fitstbl, 1, par) == [('14', 2)], \
        'Only the slit with the selected source ID should be reduced'

    # A single detector selected by detnum: the slits that fall on it are
    # reduced on it alone, including the slit that also falls on the other
    par['rdx']['maskIDs'] = None
    par['rdx']['detnum'] = 1
    assert spec.reduction_slits(fitstbl, 1, par) == [('12', 1), ('13', 1)], \
        'With detnum = 1, the slits on NRS1 should be reduced on NRS1 only'
    par['rdx']['detnum'] = [2]
    assert spec.reduction_slits(fitstbl, 1, par) == [('12', 2), ('14', 2)], \
        'With detnum = [2], the slits on NRS2 should be reduced on NRS2 only'
    par['rdx']['detnum'] = [1, 2]
    assert spec.reduction_slits(fitstbl, 1, par) == [('12', (1, 2)), ('13', 1), ('14', 2)], \
        'With both detectors selected, the slit on both should be reduced on the mosaic'

    # Only the files of one detector: the slits are reduced on that detector
    fitstbl_nrs1 = types.SimpleNamespace(
        find_frame_files=lambda ftype, calib_ID=None: cal_files[:1]
    )
    par['rdx']['detnum'] = [(1, 2)]
    assert spec.reduction_slits(fitstbl_nrs1, 1, par) == [('12', 1), ('13', 1)], \
        'With only the NRS1 files, all the slits should be reduced on NRS1'
    selected = jwst_nirspec.JWSTNIRSpecSpectrograph._select_slits(
        jwst_nirspec.JWSTNIRSpecSpectrograph._read_slits(cal_files), ['nope', '13']
    )
    assert list(selected.keys()) == ['13'], 'Only the slit named 13 should be selected'


def test_get_comb_group_cap():
    # One file per detector for 66 exposures, plus an unclassified frame,
    # whose calib group ('0') counts against the maximum of 64 groups
    spec = load_spectrograph('jwst_nirspec')
    nexp = 66
    files = [
        f'jw01287001001_11101_{i:05d}_nrs{d}_assign_wcs.fits'
        for i in range(1, nexp+1) for d in (1, 2)
    ] + ['jw01287001001_11101_99999_nrs1_other.fits']
    nfiles = len(files)
    tbl = Table({
        'filename': files, 'frametype': ['science']*(nfiles-1) + ['None'],
        'calib': np.array(['0']*nfiles, dtype=object), 'comb_id': np.arange(nfiles)+1,
        'bkg_id': np.full(nfiles, -1)
    })
    tbl = spec.get_comb_group(tbl)
    names = sorted(set(tbl['calib']), key=int)
    assert len(names) == 64, 'There should be at most 64 calibration groups.'
    assert tbl['calib'][-1] == '0', 'The unclassified frame should keep its calibration group.'
    assert max(int(n) for n in names) == 63, \
        'The counter should be capped at 63, leaving one group for the unclassified frame.'
    assert np.all(tbl['calib'][:-1:2] == tbl['calib'][1::2]), \
        'The NRS1 and NRS2 files of an exposure should be in the same calibration group.'
    # The groups must fit in the calibration bitmask
    assert BitMask(np.array(names).astype(int)).nbits == 64, \
        'The calibration groups should fit in the 64-bit calibration bitmask.'


def test_group_rawfiles():
    spec = load_spectrograph('jwst_nirspec')
    # The directory name contains "nrs", which must not affect the grouping
    files = [
        '/data/nrs_run/jw01_00001_nrs1_cal.fits', '/data/nrs_run/jw01_00001_nrs2_cal.fits',
        '/data/nrs_run/jw01_00002_nrs1_cal.fits', '/data/nrs_run/jw01_00002_nrs2_cal.fits'
    ]
    assert spec.group_rawfiles(files, det=1) == [files[0], files[2]], \
        'Only the NRS1 files should be selected for detector 1'
    assert spec.group_rawfiles(files, det=(1, 2)) == [files[:2], files[2:]], \
        'The NRS1 and NRS2 files of each exposure should be grouped together'
    # A missing detector file of an exposure is an error for the mosaic
    with pytest.raises(PypeItError, match='needs the NRS1 and NRS2 files'):
        spec.group_rawfiles(files[:3], det=(1, 2))


def test_set_slit_metadata(monkeypatch):
    # The dither offsets of the selected frames are replaced by the
    # slit-specific values (or kept, if these cannot be computed), and restored
    # when slitname is None
    spec = load_spectrograph('jwst_nirspec')
    slit_dithoff = {0: 0.25, 1: None}
    monkeypatch.setattr(
        spec, 'get_slit_dithoff', lambda fitstbl, frame, slit_name: slit_dithoff.get(frame)
    )
    fitstbl = _MockMetaData([-0.9, 0.5, 1.5], [True, True, False])

    spec.set_slit_metadata(fitstbl, '1', 'science', 'S200A2')
    assert fitstbl['dithoff'][0] == 0.25, 'The slit dither offset should be used.'
    assert fitstbl['dithoff'][1] == 0.5, \
        'The original dither offset should be kept if the slit offset is not available.'
    assert fitstbl['dithoff'][2] == 1.5, 'Frames not selected should not change.'

    spec.set_slit_metadata(fitstbl, '1', 'science', None)
    assert np.array_equal(fitstbl['dithoff'], [-0.9, 0.5, 1.5]), \
        'The original dither offsets should be restored when slitname is None.'


def test_trim_orient_slit_cutouts():
    # The cutouts of a slit on the two detectors can have different shapes;
    # trimming to the slit region and orienting must keep them separate
    spec = load_spectrograph('jwst_nirspec')
    img = rawimage.NIRSpecRawImage.__new__(rawimage.NIRSpecRawImage)
    img.spectrograph = spec
    img.detector = [spec.get_detector_par(1), spec.get_detector_par(2)]
    img.nimg = 2
    shape = (2, 256, 256)
    img.image = np.random.default_rng(11).normal(size=shape)
    img.rawimage = img.image.copy()
    img.datasec_img = np.ones(shape, dtype=int)
    img.rn2img = np.ones(shape)
    img.dq = np.zeros(shape, dtype=int)
    # Undefined raw pixels, as set by RawImage.__init__ (none here)
    img.raw_undef = np.zeros(shape, dtype=bool)
    img.proc_var = None
    img.steps = {'trim': False, 'orient': False}
    img.slit_slices = [(100, 140, 50, 250), (102, 139, 0, 150)]

    img._set_slit_datasec()
    img.trim()
    img.orient()

    expected = [
        spec.orient_image(img.detector[i], img.rawimage[i][sl[2]:sl[3], sl[0]:sl[1]])
        for i, sl in enumerate(img.slit_slices)
    ]
    assert img.image.dtype == object and len(img.image) == 2, \
        'Cutouts with different shapes should be kept in an object array.'
    for i in range(2):
        assert np.array_equal(img.image[i], expected[i]), \
            f'The image of detector {i+1} should be the oriented cutout of the slit.'
        for attr in ['rn2img', 'dq', 'datasec_img', 'raw_undef']:
            assert getattr(img, attr)[i].shape == expected[i].shape, \
                f'{attr} of detector {i+1} should have the shape of the slit cutout.'

    # The mosaic of the cutouts, with the geometry of the slit, built by the
    # base-class build_mosaic
    img.mosaic = spec.get_mosaic_par((1, 2))
    img.dark = img.dark_var = img.base_var = None
    img._bpm = None
    img.steps['build_mosaic'] = False
    spec.set_slit_mosaic(img.mosaic, [e.shape for e in expected], img.slit_slices)
    img.build_mosaic(mosaic_shape=img.mosaic.shape)
    mosaic = build_image_mosaic(
        expected, img.mosaic.tform, mosaic_shape=img.mosaic.shape, order=img.mosaic.msc_ord
    )[0]
    assert img.nimg == 1 and img.image.shape == (1, *img.mosaic.shape), \
        'The mosaic should be a single image with the shape set by set_slit_mosaic.'
    assert np.array_equal(img.image[0], mosaic), \
        'The mosaic should combine the oriented cutouts with the geometry of the slit.'
    for attr in ['rn2img', 'dq', 'datasec_img', 'det_img']:
        assert getattr(img, attr).shape == img.image.shape, \
            f'{attr} should be mosaiced with the image.'
    assert set(np.unique(img.det_img)) == {0, 1, 2}, \
        'det_img should identify the two detectors and the gap.'


def test_dq_bitmask():
    # The bits must be those of the JWST pipeline
    stdatamodels_dqflags = pytest.importorskip('stdatamodels.jwst.datamodels.dqflags')
    bitmask = imagebitmask.JWSTDQBitMask()
    expected = {k: v for k, v in stdatamodels_dqflags.pixel.items() if k != 'GOOD'}
    assert {k: 1 << i for k, i in bitmask.bits.items()} == expected, \
        'The JWST DQ bitmask should have the flags and values of the JWST pipeline.'
    dq = np.array([0, 1, 2**10, 2**11, 2**12, 2**31 + 1])
    assert np.array_equal(
        bitmask.flagged(dq, flag=['DO_NOT_USE', 'HOT', 'DEAD']),
        [False, True, True, True, False, True]
    ), 'Only the pixels with one of the selected flags should be flagged.'
