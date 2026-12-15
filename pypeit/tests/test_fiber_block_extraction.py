"""Tests for fiber block-slit extraction logic."""
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from pypeit.core import extract
from pypeit.extraction import FiberExtract
from pypeit.find_objects import FiberFindObjects
from pypeit.specobj import SpecObj
from pypeit.slittrace import SlitTraceSet
from pypeit.spectrographs.mmt_binospec import MMTBINOSPECIFUSpectrograph


spec = MMTBINOSPECIFUSpectrograph()


def test_get_fiber_blocks_det01():
    """DET01 should have 21 blocks: 5 sky (8 fibers) + 16 science (20)."""
    blocks = spec.get_fiber_blocks(1)
    assert len(blocks) == 21, f"DET01 should have 21 blocks, got {len(blocks)}"
    # Sky blocks: 1, 6, 11, 16, 21
    for b in [0, 5, 10, 15, 20]:  # 0-indexed
        assert blocks[b]['type'] == 'sky', \
            f"block {b} should be a sky block, got {blocks[b]['type']}"
        assert blocks[b]['nfibers'] == 8, \
            f"sky block {b} should have 8 fibers, got {blocks[b]['nfibers']}"
    # Science blocks
    for b in [1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19]:
        assert blocks[b]['type'] == 'science', \
            f"block {b} should be a science block, got {blocks[b]['type']}"
        assert blocks[b]['nfibers'] == 20, \
            f"science block {b} should have 20 fibers, got {blocks[b]['nfibers']}"


def test_get_fiber_blocks_det02():
    """DET02 should have 21 live blocks (dead fibers in block -1 are excluded).

    DET02 has 4 dead fibers assigned to block_id -1 in the reference profile.
    These are excluded from the returned block list, leaving 21 standard blocks.
    Some science blocks have 19 fibers instead of 20 because of those dead fibers.
    """
    blocks = spec.get_fiber_blocks(2)
    assert len(blocks) == 21, \
        f"DET02 should have 21 live blocks, got {len(blocks)}"
    # Sky blocks are at the same positions as DET01
    for b in [0, 5, 10, 15, 20]:  # 0-indexed
        assert blocks[b]['type'] == 'sky', \
            f"block {b} should be a sky block, got {blocks[b]['type']}"
        assert blocks[b]['nfibers'] == 8, \
            f"sky block {b} should have 8 fibers, got {blocks[b]['nfibers']}"
    # Science blocks have 19 or 20 fibers (some have dead fibers replaced)
    for b in [1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19]:
        assert blocks[b]['type'] == 'science', \
            f"block {b} should be a science block, got {blocks[b]['type']}"
        assert blocks[b]['nfibers'] in (19, 20), \
            f"DET02 science block {b} should have 19 or 20 fibers, got " \
            f"{blocks[b]['nfibers']}"


def test_det02_reference_is_mirrored_onto_pypeit_frame():
    """DET02 reference rows/blocks should increase with PypeIt pixel."""
    with fits.open(spec._ifu_calib_path() / 'fiber_ref_profile.fits') as hdu:
        raw = hdu[2].data.copy()
    ref = spec.load_fiber_ref_profile(2)
    live = ref['FIB_BLOCK'] >= 0

    assert np.all(np.diff(ref['TR_PIX'][live]) > 0), \
        "DET02 live TR_PIX should increase with row index"
    assert np.all(np.diff(ref['FIB_BLOCK'][live]) >= 0), \
        "DET02 FIB_BLOCK should increase with TR_PIX"
    np.testing.assert_array_equal(
        ref['FIB_ID'], raw['FIB_ID'][::-1],
        err_msg="DET02 rows should be the stored IDL rows reversed")
    raw_live = raw['FIB_BLOCK'] >= 0
    np.testing.assert_allclose(
        ref['TR_PIX'][live],
        spec.ref_mirror_pix_b - raw['TR_PIX'][raw_live][::-1],
        err_msg="DET02 TR_PIX should be mirrored about ref_mirror_pix_b")
    np.testing.assert_allclose(
        ref['TR_H3'], -raw['TR_H3'][::-1],
        err_msg="Odd Gauss-Hermite terms should change sign under the mirror")


def test_det02_dead_fibers_match_idl():
    """Issue #2220: DET02 dead fibers must be the IDL ones (B27/B79/B159/B199)."""
    ref = spec.load_fiber_ref_profile(2)
    names = np.char.strip(ref['FIB_NAME'])
    dead = set(names[ref['FIB_DEAD_FLAG'] == 1])
    assert dead == {'B27_DEAD', 'B79_DEAD', 'B159_DEAD', 'B199_DEAD'}, \
        f"Unexpected DET02 dead fibers: {sorted(dead)}"
    for name in ('B122', 'B162', 'B242', 'B294'):
        assert name in names[ref['FIB_BLOCK'] >= 0], \
            f"{name} should be a live DET02 fiber"


def test_det02_reference_profile_is_mirrored():
    """DET02 PROF_REF should be the stored profile mirrored onto PypeIt pixels."""
    with fits.open(spec._ifu_calib_path() / 'fiber_ref_profile.fits') as hdu:
        raw = hdu[3].data['PROF_REF'].astype(float)
    np.testing.assert_allclose(spec._load_ref_spatial_profile(1), raw[0],
                               err_msg="DET01 PROF_REF should be unchanged")
    prof = spec._load_ref_spatial_profile(2)
    x = np.arange(raw.shape[1], dtype=float)
    pix = np.array([500, 2000, 3500])
    np.testing.assert_allclose(prof[pix],
                               np.interp(spec.ref_mirror_pix_b - pix, x, raw[1]),
                               err_msg="DET02 PROF_REF should be mirrored")


def test_det02_live_reference_matches_mirrored_fibers():
    """Matching the mirrored DET02 positions should recover every live fiber by name."""
    ref = spec.load_fiber_ref_profile(2)
    live = ref['FIB_BLOCK'] >= 0
    meta = spec.get_fiber_metadata(2, np.round(ref['TR_PIX'][live]).astype(int),
                                   ref['TR_PIX'][live].astype(float))
    np.testing.assert_array_equal(meta['fiber_id'], ref['FIB_ID'][live],
                                  err_msg="Every live DET02 fiber should match itself")


@pytest.mark.parametrize('det', [1, 2])
def test_science_fiber_layout_indices_match_by_name(det):
    """Each science fiber should map to the layout entry with its own name."""
    ref = spec.load_fiber_ref_profile(det)
    names = np.char.strip(ref['FIB_NAME'])
    types = np.where(np.char.startswith(names, 'SKY'), 'SKY', 'SCI')
    idx = spec.get_science_fiber_layout_indices(det, ref['FIB_ID'], types)
    with fits.open(spec._ifu_calib_path() / 'bino_IFU_sky_layout.fits') as hdu:
        layout_names = np.char.strip(hdu[1].data[0]['TARGET_NAME'])
    mapped = idx >= 0
    assert mapped.sum() == (320 if det == 1 else 316), \
        f"DET{det:02d}: unexpected number of mapped science fibers {mapped.sum()}"
    np.testing.assert_array_equal(layout_names[idx[mapped]], names[mapped],
                                  err_msg="Layout entry name should match fiber name")
    assert all('_DEAD' in n for n in names[~mapped & (types == 'SCI')]), \
        "Only dead science fibers should be unmapped"


def test_block_fiber_positions():
    """Fiber positions within blocks should be monotonically ordered."""
    blocks = spec.get_fiber_blocks(1)
    for block in blocks:
        positions = block['fiber_positions']
        assert np.all(np.diff(positions) > 0), \
            f"Block {block['block_id']} positions not monotonic"


def test_block_gaps():
    """Inter-block gaps should be > 50 pixels."""
    blocks = spec.get_fiber_blocks(1)
    for i in range(len(blocks) - 1):
        gap = blocks[i+1]['min_pix'] - blocks[i]['max_pix']
        assert gap > 50, f"Gap between blocks {i} and {i+1} is only {gap:.1f} px"


def test_fiber_position_shift_from_slits():
    """The slit-derived fiber shift should recover the observed bulk offset."""
    blocks = spec.get_fiber_blocks(1)
    nspec = 11
    shift = 3.25
    margin = 7.0
    left = np.zeros((nspec, len(blocks)))
    right = np.zeros_like(left)
    for i, block in enumerate(blocks):
        left[:, i] = block['min_pix'] + shift - margin
        right[:, i] = block['max_pix'] + shift + margin

    slits = SlitTraceSet(left, right, 'Fiber', nspat=4096,
                         PYP_SPEC='mmt_binospec_ifu')
    recovered = spec.get_fiber_position_shift(slits, 1)
    assert np.isclose(recovered, shift), \
        f"recovered fiber shift should be {shift}, got {recovered:.4f}"


def test_ifu_config_specific_keeps_standard_tilts():
    """IFU config overrides should keep the intended tilt fit orders."""
    fitstbl_row = Table({'dispname': ['x270'], 'decker': ['IFU']})
    par = spec.config_specific_par(fitstbl_row)

    assert par['calibrations']['tilts']['spat_order'] == 3, \
        "IFU tilt spat_order should be 3, got " \
        f"{par['calibrations']['tilts']['spat_order']}"
    assert par['calibrations']['tilts']['spec_order'] == 5, \
        "IFU tilt spec_order should be 5, got " \
        f"{par['calibrations']['tilts']['spec_order']}"
    assert par['calibrations']['tilts']['maxdev2d'] == 0.5, \
        "IFU tilt maxdev2d should be 0.5, got " \
        f"{par['calibrations']['tilts']['maxdev2d']}"
    assert par['calibrations']['wavelengths']['n_final'] == 5, \
        "IFU wavelengths n_final should be 5, got " \
        f"{par['calibrations']['wavelengths']['n_final']}"
    assert par['reduce']['skysub']['bspline_spacing'] == 1.05, \
        "x270 bspline_spacing should be 1.05, got " \
        f"{par['reduce']['skysub']['bspline_spacing']}"


def test_det02_static_illumination_is_mirror_mapped():
    """DET02 illumination should be reversed to follow the reversed reference rows."""
    illum_file = spec._ifu_calib_path() / 'fiber_illumination.fits'
    with fits.open(illum_file) as hdu:
        raw = hdu[1].data['F_ILLUM'].copy()

    np.testing.assert_allclose(
        spec.load_fiber_illumination(1), raw[0],
        err_msg="DET01 illumination should match the stored side-A row")
    np.testing.assert_allclose(
        spec.load_fiber_illumination(2), raw[1][::-1],
        err_msg="DET02 illumination should be the side-B row reversed onto "
                "PypeIt's reference order")


def test_attach_fiber_throughput_maps_by_id():
    """``fiber_throughput`` should be looked up by MASKDEF_ID."""
    sobjs = [
        SimpleNamespace(MASKDEF_ID=42),
        SimpleNamespace(MASKDEF_ID=99),
        SimpleNamespace(MASKDEF_ID=None),
    ]
    fiber_flatimages = SimpleNamespace(
        fiber_ids=np.array([42, 99]),
        fiber_throughput=np.array([1.05, 1.35]))
    spectrograph = SimpleNamespace()  # no load_fiber_illumination

    FiberFindObjects._attach_fiber_throughput(
        sobjs, fiber_flatimages, spectrograph, det=1)

    assert sobjs[0].fiber_throughput == 1.05, \
        f"MASKDEF_ID=42 should map to throughput 1.05, got {sobjs[0].fiber_throughput}"
    assert sobjs[1].fiber_throughput == 1.35, \
        f"MASKDEF_ID=99 should map to throughput 1.35, got {sobjs[1].fiber_throughput}"
    assert sobjs[2].fiber_throughput == 1.0, \
        f"MASKDEF_ID=None should fall back to unity, got {sobjs[2].fiber_throughput}"


def test_attach_fiber_throughput_falls_back_to_unity():
    """Missing flat / throughput should yield unity scalars."""
    sobjs = [SimpleNamespace(MASKDEF_ID=42)]
    spectrograph = SimpleNamespace()
    FiberFindObjects._attach_fiber_throughput(
        sobjs, None, spectrograph, det=1)
    assert sobjs[0].fiber_throughput == 1.0, \
        "missing flat/throughput should yield a unity scalar, got " \
        f"{sobjs[0].fiber_throughput}"


def test_attach_fiber_throughput_multiplies_in_static_illumination():
    """Static fiber_illumination should multiply the flat-derived scalar."""
    sobjs = [
        SimpleNamespace(MASKDEF_ID=42),
        SimpleNamespace(MASKDEF_ID=99),
    ]
    fiber_flatimages = SimpleNamespace(
        fiber_ids=np.array([42, 99]),
        fiber_throughput=np.array([1.0, 1.30]))
    spectrograph = SimpleNamespace(
        load_fiber_illumination=lambda _det: np.array([0.95, 1.05]),
        load_fiber_ref_profile=lambda _det: {'FIB_ID': np.array([42, 99])})

    FiberFindObjects._attach_fiber_throughput(
        sobjs, fiber_flatimages, spectrograph, det=1)

    np.testing.assert_allclose(
        sobjs[0].fiber_throughput, 1.0 * 0.95,
        err_msg="static illumination (0.95) should multiply the flat scalar (1.0)")
    np.testing.assert_allclose(
        sobjs[1].fiber_throughput, 1.30 * 1.05,
        err_msg="static illumination (1.05) should multiply the flat scalar (1.30)")


def test_identify_fibers_in_block():
    """Given fiber peak positions within a block, identify each fiber."""
    blocks = spec.get_fiber_blocks(1)
    # Use the reference positions as "detected" positions for block 2 (science, 20 fibers)
    block = blocks[1]  # block 2 (0-indexed = 1)
    detected_positions = block['fiber_positions']
    result = spec.identify_fibers_in_block(
        det=1, block_idx=1, detected_positions=detected_positions)
    assert len(result['fiber_id']) == 20, \
        f"block 2 should yield 20 fiber ids, got {len(result['fiber_id'])}"
    assert len(result['fiber_name']) == 20, \
        f"block 2 should yield 20 fiber names, got {len(result['fiber_name'])}"
    # All should match since we used reference positions
    assert np.all(result['fiber_id'] > 0), \
        "all fibers should match when reference positions are used as detections; " \
        f"unmatched: {np.sum(result['fiber_id'] <= 0)}"


def test_identify_fibers_with_offset():
    """Fibers should still match with a small position offset."""
    blocks = spec.get_fiber_blocks(1)
    block = blocks[1]
    # Add 2-pixel offset (simulating flexure)
    detected_positions = block['fiber_positions'] + 2.0
    result = spec.identify_fibers_in_block(
        det=1, block_idx=1, detected_positions=detected_positions)
    assert np.all(result['fiber_id'] > 0), \
        "all fibers should still match with a 2-pixel offset; unmatched: " \
        f"{np.sum(result['fiber_id'] <= 0)}"


def _fake_preextract_findobj(radii, seed=2222):
    """Build a minimal FiberFindObjects and fiber list for pre-extraction tests."""
    rng = np.random.default_rng(seed)
    nspec, nspat = 200, 160
    spec_pix = np.arange(nspec)
    # Two blocks of fibers separated by an unassigned gap
    centers = np.concatenate([20. + 6.9*np.arange(5), 100. + 6.9*np.arange(5)])
    centers += rng.uniform(-0.5, 0.5, size=centers.size)
    slitid = np.repeat([1, 2], 5)

    slitmask = np.full((nspec, nspat), -1, dtype=int)
    slitmask[:, 14:54] = 1
    slitmask[:, 94:134] = 2
    image = rng.normal(100., 10., size=(nspec, nspat))
    ivar = np.full((nspec, nspat), 0.01)
    ivar[rng.uniform(size=ivar.shape) < 0.01] = 0.
    gpm = ivar > 0
    gpm[rng.uniform(size=gpm.shape) < 0.01] = False
    waveimg = np.where(slitmask >= 0, 5000. + spec_pix[:, None]
                       + 0.01*np.arange(nspat)[None, :], 0.)

    fobj = object.__new__(FiberFindObjects)
    fobj.sciImg = SimpleNamespace(image=image, ivar=ivar,
                                  select_flag=lambda invert=False: gpm)
    fobj.slits = SimpleNamespace(slit_img=lambda initial=False: slitmask)
    fobj.waveimg = waveimg
    fobj.wv_calib = None

    def make_sobjs():
        return [SimpleNamespace(TRACE_SPAT=c + 0.004*(spec_pix - nspec/2),
                                BOX_R_PIX=r, SLITID=s, MASKDEF_ID=i)
                for i, (c, r, s) in enumerate(zip(centers, radii, slitid))]

    return fobj, make_sobjs


def test_preextract_fast_path_matches_loop_with_nonuniform_radii():
    radii = np.array([3.21, 3.48, 3.30, 3.45, 3.25, 3.40, 3.22, 3.35, 3.47, 3.29])
    fobj, make_sobjs = _fake_preextract_findobj(radii)

    loop = make_sobjs()
    fobj._preextract_fibers_loop(loop)

    def no_fallback(sobjs):
        raise AssertionError('Fast path fell back to the per-fiber loop')
    fobj._preextract_fibers_loop = no_fallback
    fast = make_sobjs()
    fobj._preextract_fibers(fast)

    for f, l in zip(fast, loop):
        assert np.array_equal(f.BOX_MASK, l.BOX_MASK)
        assert np.allclose(f.BOX_COUNTS, l.BOX_COUNTS, rtol=1e-12, atol=0)
        assert np.allclose(f.BOX_COUNTS_IVAR, l.BOX_COUNTS_IVAR, rtol=1e-12, atol=0)
        assert np.allclose(f.BOX_WAVE, l.BOX_WAVE, rtol=1e-12, atol=0)


def test_preextract_loop_matches_full_detector_boxcar():
    fobj, make_sobjs = _fake_preextract_findobj(np.linspace(3.2, 3.5, 10))
    cropped = make_sobjs()
    fobj._preextract_fibers_loop(cropped)

    image, ivar = fobj.sciImg.image, fobj.sciImg.ivar
    gpm = fobj.sciImg.select_flag(invert=True)
    slitmask = fobj.slits.slit_img()
    for sobj, expected in zip(cropped, make_sobjs()):
        other_slit = (slitmask != expected.SLITID) & (slitmask != -1)
        wave, flux, flux_ivar, _, _, box_gpm, _, _, _, _, _ = extract.extract_boxcar(
            expected.BOX_R_PIX, expected.TRACE_SPAT, image, ivar, gpm & ~other_slit,
            fobj.waveimg, np.zeros_like(image))
        np.testing.assert_array_equal(sobj.BOX_MASK, box_gpm)
        np.testing.assert_allclose(sobj.BOX_COUNTS, flux, rtol=1e-12, atol=0)
        np.testing.assert_allclose(sobj.BOX_COUNTS_IVAR, flux_ivar, rtol=1e-12, atol=0)
        np.testing.assert_allclose(sobj.BOX_WAVE, wave, rtol=1e-12, atol=0)


def _full_detector_profile(flatimg, slitmask, trace, radius, slitid):
    """Row-by-row empirical profile over the whole detector."""
    nspec, nspat = flatimg.shape
    columns = np.arange(nspat)
    profile = np.zeros((nspec, nspat))
    for row in range(nspec):
        aperture = ((np.abs(columns - trace[row]) <= radius)
                    & ((slitmask[row] == slitid) | (slitmask[row] == -1)))
        if not aperture.any():
            continue
        good = aperture & np.isfinite(flatimg[row]) & (flatimg[row] > 0)
        if good.sum() >= max(3, aperture.sum() // 2):
            profile[row, good] = flatimg[row, good] / flatimg[row, good].sum()
        else:
            profile[row, aperture] = 1 / aperture.sum()
    return profile


def _fake_fiber_frame(seed=7):
    """
    A tilted fiber near a slit edge, with a flat, a science image and masked
    pixels.
    """
    rng = np.random.default_rng(seed)
    nspec, nspat = 120, 90
    rows = np.arange(nspec)
    trace = 57.6 + 0.03*(rows - nspec/2)
    slitmask = np.full((nspec, nspat), -1, dtype=int)
    slitmask[:, 25:58] = 1
    slitmask[:, 61:] = 2
    psf = np.exp(-0.5*((np.arange(nspat)[None, :] - trace[:, None]) / 1.6)**2)
    flatimg = 5e3*psf + rng.normal(0, 5, size=psf.shape)
    flatimg[rng.uniform(size=psf.shape) < 0.03] = np.nan
    flatimg[40:44] = -1.
    image = 800*psf + rng.normal(0, 3, size=psf.shape)
    ivar = np.full(psf.shape, 1/9.)
    gpm = rng.uniform(size=psf.shape) > 0.02
    waveimg = np.where(slitmask != 2, 6000. + 0.3*rows[:, None] + 0.001*np.arange(nspat), 0.)
    skyimg = np.full(psf.shape, 20.)
    return trace, slitmask, flatimg, image, ivar, gpm, waveimg, skyimg


def test_fiber_profile_matches_full_detector_profile():
    trace, slitmask, flatimg, *_ = _fake_fiber_frame()
    sobj = SimpleNamespace(TRACE_SPAT=trace, BOX_R_PIX=3.4, SLITID=1)
    profile, columns = FiberExtract.build_empirical_profile(flatimg, slitmask, sobj)

    embedded = np.zeros(flatimg.shape)
    embedded[:, columns] = profile
    expected = _full_detector_profile(flatimg, slitmask, trace, 3.4, 1)
    np.testing.assert_allclose(embedded, expected, rtol=1e-12, atol=0)
    # A sky stamp is this profile times the sky spectrum, so it is exact too.
    sky = np.linspace(10., 30., flatimg.shape[0])
    stamp = np.zeros(flatimg.shape)
    stamp[:, columns] += profile * sky[:, None]
    np.testing.assert_allclose(stamp, expected * sky[:, None], rtol=1e-12, atol=0)


def test_cropped_fiber_extraction_matches_full_detector():
    trace, slitmask, flatimg, image, ivar, gpm, waveimg, skyimg = _fake_fiber_frame()

    def fiber():
        sobj = SpecObj('Fiber', 'DET01', SLITID=1)
        sobj.TRACE_SPAT = trace.copy()
        sobj.BOX_R_PIX = 3.4
        return sobj

    full, cropped = fiber(), fiber()
    profile, columns = FiberExtract.build_empirical_profile(flatimg, slitmask, cropped)
    full_profile = np.zeros(image.shape)
    full_profile[:, columns] = profile
    thismask = (slitmask == 1) | (slitmask == -1)
    mask = gpm & thismask

    full.extract_boxcar(image, ivar, mask, waveimg, skyimg, flatimg=flatimg)
    full.extract_optimal(image, ivar, mask, waveimg, skyimg, thismask, full_profile,
                         flatimg=flatimg)
    crop = lambda a: a[:, columns]
    cropped.extract_boxcar(crop(image), crop(ivar), crop(mask), crop(waveimg), crop(skyimg),
                           flatimg=crop(flatimg), spat_offset=columns.start)
    cropped.extract_optimal(crop(image), crop(ivar), crop(mask), crop(waveimg), crop(skyimg),
                            crop(thismask), profile, flatimg=crop(flatimg),
                            spat_offset=columns.start)

    np.testing.assert_array_equal(cropped.TRACE_SPAT, trace)
    for prefix in ('BOX', 'OPT'):
        np.testing.assert_array_equal(getattr(cropped, f'{prefix}_MASK'),
                                      getattr(full, f'{prefix}_MASK'))
        for field in ('WAVE', 'COUNTS', 'COUNTS_IVAR', 'COUNTS_SKY', 'FLAT'):
            name = f'{prefix}_{field}'
            np.testing.assert_allclose(getattr(cropped, name), getattr(full, name),
                                       rtol=1e-12, atol=1e-12, err_msg=name)


def test_optimal_extraction_without_a_trace():
    """
    The trace is only needed when every pixel of a row is masked, so a
    spectrum without one still extracts.
    """
    trace, slitmask, flatimg, image, ivar, gpm, waveimg, skyimg = _fake_fiber_frame()
    profile, columns = FiberExtract.build_empirical_profile(
        flatimg, slitmask, SimpleNamespace(TRACE_SPAT=trace, BOX_R_PIX=3.4, SLITID=1))
    thismask = ((slitmask == 1) | (slitmask == -1))[:, columns]
    mask = gpm[:, columns] & thismask
    crop = lambda a: a[:, columns]

    spectra = []
    for spat in (trace.copy(), None):
        sobj = SpecObj('Fiber', 'DET01', SLITID=1)
        sobj.TRACE_SPAT = spat
        sobj.BOX_R_PIX = 3.4
        sobj.extract_optimal(crop(image), crop(ivar), mask, crop(waveimg), crop(skyimg),
                             thismask, profile, spat_offset=columns.start)
        spectra.append(sobj)
    np.testing.assert_array_equal(spectra[1].OPT_COUNTS, spectra[0].OPT_COUNTS)
    np.testing.assert_array_equal(spectra[1].OPT_WAVE, spectra[0].OPT_WAVE)


@pytest.mark.parametrize('center', [-20., 140.])
def test_footprint_of_a_trace_off_the_detector_is_empty(center):
    columns = FiberExtract.fiber_footprint(np.full(10, center), 3.4, 100)
    assert np.zeros((10, 100))[:, columns].shape == (10, 0)


def test_footprint_is_clipped_at_the_detector_edges():
    assert FiberExtract.fiber_footprint(np.array([1., 2.]), 3.4, 100) == slice(0, 8)
    assert FiberExtract.fiber_footprint(np.array([97., 98.]), 3.4, 100) == slice(92, 100)


def test_preextract_fast_path_uses_each_fiber_radius():
    # A unit image summed over each aperture gives its full width, 2*BOX_R_PIX
    radii = np.array([3.21, 3.48, 3.30, 3.45, 3.25, 3.40, 3.22, 3.35, 3.47, 3.29])
    fobj, make_sobjs = _fake_preextract_findobj(radii)
    fobj.sciImg.image = np.ones_like(fobj.sciImg.image)
    fobj.sciImg.select_flag = lambda invert=False: np.ones_like(fobj.sciImg.image, dtype=bool)
    sobjs = make_sobjs()
    fobj._preextract_fibers(sobjs)
    for s in sobjs:
        assert np.allclose(s.BOX_COUNTS[s.BOX_MASK], 2*s.BOX_R_PIX)


def test_fiber_half_spacings_uniform_block():
    """Evenly spaced fibers all get half the spacing."""
    centers = 100.0 + 6.6 * np.arange(5)
    np.testing.assert_allclose(
        FiberFindObjects._fiber_half_spacings(centers, 10.0), 3.3,
        err_msg="Uniform spacing should give a half-spacing radius everywhere")


def test_fiber_half_spacings_dead_neighbor_of_end_fiber():
    """An end fiber next to a dead slot should not get a doubled aperture."""
    # Second fiber of the block is dead, leaving a 2x gap after the first.
    centers = 100.0 + 6.6 * np.array([0, 2, 3, 4, 5, 6])
    half = FiberFindObjects._fiber_half_spacings(centers, 10.0)
    np.testing.assert_allclose(half, 3.3,
                               err_msg="End fiber beside a dead slot should "
                                       "keep the typical radius")
    # Same at the other end of the block.
    half = FiberFindObjects._fiber_half_spacings(centers[::-1].max() - centers[::-1]
                                                 + 100.0, 10.0)
    np.testing.assert_allclose(half, 3.3)


def test_fiber_half_spacings_single_fiber():
    """A single-fiber block falls back to the supplied radius."""
    np.testing.assert_allclose(
        FiberFindObjects._fiber_half_spacings(np.array([42.0]), 5.0), [5.0])


@pytest.mark.parametrize('det', [1, 2])
def test_reference_block_apertures_not_widened(det):
    """No reference fiber should get an aperture widened across a dead slot."""
    for block in spec.get_fiber_blocks(det):
        half = FiberFindObjects._fiber_half_spacings(block['fiber_positions'], 0.0)
        typical = np.median(np.diff(block['fiber_positions'])) / 2.0
        assert np.all(half <= typical * 1.5), \
            f"DET{det:02d} block {block['block_id']}: aperture wider than " \
            f"typical ({half.max():.2f} > {typical:.2f} px)"


def test_reference_block_apertures_only_change_at_dead_gaps():
    """Only the three DET02 end fibers beside a dead slot should change radius."""
    nchanged = {}
    for det in (1, 2):
        nchanged[det] = 0
        for block in spec.get_fiber_blocks(det):
            pos = block['fiber_positions']
            spacings = np.diff(pos)
            neighbor = np.concatenate(([spacings[0]],
                                       np.minimum(spacings[:-1], spacings[1:]),
                                       [spacings[-1]])) / 2.0
            half = FiberFindObjects._fiber_half_spacings(pos, 0.0)
            nchanged[det] += int(np.sum(~np.isclose(half, neighbor)))
    assert nchanged == {1: 0, 2: 3}, f"Unexpected radius changes: {nchanged}"
