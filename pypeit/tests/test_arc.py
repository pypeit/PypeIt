"""
Module to run tests on ararclines
"""
import pytest
import numpy as np

from pypeit.core import arc
from pypeit.core import skyspec


def test_detect_lines():
    # Using Paranal night sky as an 'arc'
    arx_sky = skyspec.load_sky_spectrum('paranal_sky.fits')
    arx_amp_true, arx_amp, arx_cent, arx_wid, arx_centerr, arx_w, arx_yprep, _ \
            = arc.detect_lines(arx_sky.flux)
    assert (len(arx_w) > 3275)

# Many more functions in pypeit.core.arc that need tests!


def test_get_censpec_matches_full_mask():
    from astropy import stats

    rng = np.random.default_rng(11)
    nspec, nspat = 60, 80
    arcimg = 50.0 + rng.normal(scale=2.0, size=(nspec, nspat))
    slitmask = np.full((nspec, nspat), -1, dtype=int)
    slitmask[:,5:25] = 15
    slitmask[:,40:65] = 52
    gpm = rng.random((nspec, nspat)) > 0.05

    spec = np.arange(nspec)
    slit_cen = np.column_stack([
        14.5 + 2.0 * (spec / nspec),
        52.0 - 3.0 * (spec / nspec),
        np.full(nspec, -10.0)
    ])
    box_rad = 3.0

    arc_spec, arc_bpm, bpm_mask = arc.get_censpec(
        slit_cen, slitmask, arcimg, gpm=gpm, box_rad=box_rad, verbose=False
    )

    # Compare against uncropped full-detector mask reference
    full_gpm = gpm & (slitmask != -1) & (arcimg < 1e10)
    spat = np.arange(nspat)
    expected = np.zeros_like(slit_cen)
    for islit in range(slit_cen.shape[1]):
        arcmask = full_gpm & (np.absolute(spat[None,:] - slit_cen[:,islit,None]) < box_rad)
        indx = np.nonzero(np.any(arcmask, axis=0))[0]
        if len(indx) == 0:
            expected[:,islit] = np.nan
            continue
        left, right = np.clip([indx[0] - 4, indx[-1] + 5], 0, nspat)
        expected[:,islit] = stats.sigma_clipped_stats(
            arcimg[:,left:right], mask=np.logical_not(arcmask[:,left:right]),
            sigma=3.0, axis=1, cenfunc=np.nanmedian, stdfunc=np.nanstd
        )[1]
    expected_bpm = np.isnan(expected)
    expected[expected_bpm] = 0.0

    assert np.array_equal(arc_spec, expected), 'Cropped get_censpec must match full-mask reference'
    assert np.array_equal(arc_bpm, expected_bpm), 'get_censpec bpm must match reference'
    assert np.array_equal(bpm_mask, np.all(expected_bpm, axis=0)), \
        'get_censpec slit mask must match reference'
    assert bpm_mask[2], 'Off-detector trace must be flagged as masked'

