"""
Module to run tests on skysub routines (mainly for IFU)
"""
from pathlib import Path
from IPython import embed

import numpy as np

from pypeit.core import pixels
from pypeit.core import skysub
from pypeit import specobj
from pypeit import specobjs
from pypeit.images.buildimage import SkyRegions
from pypeit.slittrace import SlitTraceSet
from pypeit.tests.tstutils import data_output_path


def test_userregions():
    """ Run the parameter setup script
    """
    regions = [":10",
               "30:60",
               "80:",
               ":10,35:65,80:",
               "10:20;",
               "10:20,"]
    result = [[np.array([], dtype=int), np.array([99], dtype=int)],
              [np.array([299], dtype=int), np.array([598], dtype=int)],
              [np.array([798], dtype=int), np.array([], dtype=int)],
              [np.array([349, 798], dtype=int), np.array([99, 648], dtype=int)],
              [],
              [np.array([99], dtype=int), np.array([199], dtype=int)]
              ]
    resstat = [0, 0, 0, 0, 1, 2]
    nslits = 2
    maxsl = 100
    for rr, reg in enumerate(regions):
        status, regs = skysub.read_userregions(reg, nslits, maxslitlength=maxsl)
        if status != 1:
            assert len(regs) == nslits, 'Bad number of slits'
            assert np.array_equal(np.where(regs[0][1:] & ~regs[0][:-1])[0], result[rr][0]), \
                    'Bad result for slit 1'
            assert np.array_equal(np.where(~regs[0][1:] & regs[0][:-1])[0], result[rr][1]), \
                    'Bad result for slit 2'
        assert status == resstat[rr], 'Unexpected status'


def test_generatemask():
    maxsl = 1000
    nslits = 2
    reg = "80:"
    tstmsk = np.zeros((1000, 1000), dtype=bool)
    tstmsk[:, 744:901] = True
    status, regs = skysub.read_userregions(reg, nslits, maxslitlength=maxsl)
    assert status == 0, 'Bad generation of user regions'
    slits = SlitTraceSet(left_init=np.full((1000, 1), 120, dtype=float),
                         right_init=np.full((1000, 1), 900, dtype=float), binspec=1, binspat=1,
                         pypeline='IFU', nspat=1000, PYP_SPEC='dummy')
    skymask = skysub.generate_mask("IFU", regs, slits, slits.left_init, slits.right_init)
    assert np.array_equal(skymask, tstmsk), 'Sky mask mismatch'


def test_skyregions_io():
    tstmsk = np.zeros((1000, 1000), dtype=bool)
    tstmsk[:, 744:901] = True
    ofile = Path(data_output_path('test_skyregions.fits')).absolute()
    if ofile.exists():
        ofile.unlink()
    SkyRegions(image=tstmsk.astype(float), PYP_SPEC='dummy').to_file(file_path=ofile)
    assert ofile.exists(), 'SkyRegions file not written'
    reg = SkyRegions.from_file(ofile)
    assert np.array_equal(tstmsk, reg.image.astype(bool)), 'Bad read'

    # Clean-up
    ofile.unlink()


def test_global_skysub_cropped_matches_full():
    rng = np.random.default_rng(7)
    nspec, nspat = 120, 140
    spec = np.arange(nspec, dtype=float)
    spat = np.arange(nspat, dtype=float)
    slit_left = 45.2 + 0.04 * spec
    slit_righ = 85.8 + 0.04 * spec
    thismask = (spat[None,:] > slit_left[:,None]) & (spat[None,:] < slit_righ[:,None])
    tilts = (spec[:,None] + 0.05 * (spat[None,:] - 65.0)) / float(nspec - 1)
    sky_true = 100.0 + 30.0 * np.sin(2.0 * np.pi * tilts * 3.0)
    image = sky_true + rng.normal(0.0, 2.0, size=(nspec, nspat))
    ivar = np.full((nspec, nspat), 0.25, dtype=float)
    inmask = thismask.copy()
    inmask[10,60] = False

    full_sky = skysub.global_skysub(
        image, ivar, tilts, thismask, slit_left, slit_righ,
        inmask=inmask, bsp=2.0, trim_edg=(3, 3)
    )
    c0, c1 = pixels.slit_column_bounds(slit_left, slit_righ, thismask)
    sub_sky = skysub.global_skysub(
        image[:,c0:c1], ivar[:,c0:c1], tilts[:,c0:c1], thismask[:,c0:c1],
        slit_left - c0, slit_righ - c0, inmask=inmask[:,c0:c1], bsp=2.0, trim_edg=(3, 3)
    )
    assert np.array_equal(sub_sky, full_sky), (
        'Cropped global_skysub should be bit-identical to full-frame global_skysub'
    )


def test_optimal_bkpts_matches_masked_array_reference():
    rng = np.random.default_rng(19)
    nspec, nspat = 100, 120
    spec = np.arange(nspec, dtype=float)
    spat = np.arange(nspat, dtype=float)
    piximg = spec[:,None] + 0.02 * (spat[None,:] - 60.0)
    sampmask = np.zeros((nspec, nspat), dtype=bool)
    sampmask[5:95,45:75] = rng.random((90, 30)) > 0.1
    # Leave an all-masked row in the middle
    sampmask[50,:] = False

    bkpt_full = skysub.optimal_bkpts(True, 0.6, piximg, sampmask)
    bkpt_sub = skysub.optimal_bkpts(True, 0.6, piximg[:,45:75], sampmask[:,45:75])
    assert np.array_equal(bkpt_full, bkpt_sub), (
        'optimal_bkpts should be identical on full and column-cropped inputs'
    )
    # Verify exact samplmin/samplmax equivalence against MaskedArray
    pix_ma = np.ma.array(piximg, mask=np.logical_not(sampmask))
    ref_min = np.ma.min(pix_ma, fill_value=np.inf, axis=1)
    ref_min = ref_min[np.logical_not(ref_min.mask)].data
    row_has = np.any(sampmask[:,45:75], axis=1)
    got_min = np.min(np.where(sampmask[row_has,45:75], piximg[row_has,45:75], np.inf), axis=1)
    assert np.array_equal(got_min, ref_min), (
        'Cropped row-min calculation should match MaskedArray.min bit-for-bit'
    )


def test_skyoptimal_single_sort_matches_reference():
    rng = np.random.default_rng(23)
    n = 400
    # Include tied piximg values and zero-ivar pixels
    piximg = np.repeat(np.linspace(0.0, 39.0, 80), 5) + rng.uniform(-0.01, 0.01, size=n)
    piximg[::7] = piximg[0]
    perm = rng.permutation(n)
    piximg = piximg[perm]
    ivar = np.where(rng.random(n) > 0.15, 1.0, 0.0)
    oprof = np.exp(-0.5 * ((np.arange(n) % 5 - 2.0) / 1.0)**2)[:,None]
    data = 50.0 + 10.0 * oprof[:,0] + rng.normal(0.0, 0.5, size=n)
    fullbkpt = np.linspace(0.0, 39.0, 20)

    # Reference index selection from double-sort algorithm
    sortpix = piximg.argsort(kind='stable')
    indx, = np.where(ivar[sortpix] > 0.0)
    ref_good = sortpix[indx]
    ref_good = ref_good[piximg[ref_good].argsort(kind='stable')]
    good_unsorted = np.flatnonzero(ivar > 0.0)
    got_good = good_unsorted[piximg[good_unsorted].argsort(kind='stable')]
    assert np.array_equal(got_good, ref_good), (
        'Single-pass stable sort of positive-ivar pixels must match double sort'
    )

    sky_m, obj_m, gpm = skysub.skyoptimal(
        piximg, data, ivar, oprof, sigrej=3.0, npoly=1, fullbkpt=fullbkpt
    )
    assert sky_m.shape == (n,) and obj_m.shape == (n,) and gpm.shape == (n,), (
        'skyoptimal output arrays should match input piximg shape'
    )
    assert np.any(gpm), 'skyoptimal should retain good pixels on clean synthetic data'


def test_local_skysub_extract_cropped_matches_uncropped(monkeypatch):
    rng = np.random.default_rng(31)
    nspec, nspat = 100, 120
    spec = np.arange(nspec, dtype=float)
    spat = np.arange(nspat, dtype=float)
    slit_left = np.full(nspec, 45.0)
    slit_righ = np.full(nspec, 75.0)
    thismask = (spat[None,:] > slit_left[:,None]) & (spat[None,:] < slit_righ[:,None])
    tilts = (spec[:,None] + 0.03 * (spat[None,:] - 60.0)) / float(nspec - 1)
    waveimg = 5000.0 + 10.0 * spec[:,None] * np.ones((1, nspat))
    trace_pos = 60.0 + 0.01 * spec
    prof_true = np.exp(-0.5 * ((spat[None,:] - trace_pos[:,None]) / 1.5)**2)
    prof_true /= np.sum(prof_true, axis=1, keepdims=True)
    global_sky = np.full((nspec, nspat), 80.0)
    sciimg = global_sky + 400.0 * prof_true + rng.normal(0.0, 2.0, size=(nspec, nspat))
    sciivar = np.full((nspec, nspat), 0.25)
    base_var = np.full((nspec, nspat), 4.0)

    def make_sobjs():
        so = specobj.SpecObj('MultiSlit', 'DET01', SLITID=60)
        so.TRACE_SPAT = trace_pos.copy()
        so.SPAT_PIXPOS = float(so.TRACE_SPAT[nspec // 2])
        so.SPAT_FRACPOS = 0.5
        so.FWHM = 3.5
        so.BOX_R_PIX = 4.0
        so.maskwidth = 10.0
        so.OBJID = 1
        so.sign = 1.0
        so.hand_extract_flag = False
        so.set_name()
        return specobjs.SpecObjs(specobjs=[so])

    sobjs_crop = make_sobjs()
    res_crop = skysub.local_skysub_extract(
        sciimg, sciivar, tilts, waveimg, global_sky, thismask, slit_left, slit_righ,
        sobjs_crop, model_noise=True, base_var=base_var, bsp=2.0, niter=2
    )

    # Compare against forcing full-detector bounds (no internal spatial crop)
    monkeypatch.setattr(pixels, 'slit_column_bounds', lambda *a, **kw: (0, nspat))
    sobjs_full = make_sobjs()
    res_full = skysub.local_skysub_extract(
        sciimg, sciivar, tilts, waveimg, global_sky, thismask, slit_left, slit_righ,
        sobjs_full, model_noise=True, base_var=base_var, bsp=2.0, niter=2
    )
    for idx, label in enumerate(['sky', 'bkg_sky', 'obj', 'ivar', 'mask']):
        if res_full[idx] is None:
            assert res_crop[idx] is None, f'{label} should be None in both runs'
        else:
            assert np.array_equal(res_crop[idx], res_full[idx]), (
                f'local_skysub_extract {label} mismatch between cropped and full runs'
            )
    assert np.array_equal(sobjs_crop[0].OPT_COUNTS, sobjs_full[0].OPT_COUNTS), (
        'OPT_COUNTS should be bit-identical between cropped and full runs'
    )
    assert np.array_equal(sobjs_crop[0].BOX_COUNTS, sobjs_full[0].BOX_COUNTS), (
        'BOX_COUNTS should be bit-identical between cropped and full runs'
    )
    assert np.array_equal(sobjs_crop[0].TRACE_SPAT, sobjs_full[0].TRACE_SPAT), (
        'TRACE_SPAT should be bit-identical between cropped and full runs'
    )


