"""
Module to run tests on image rectification and resampling routines.
"""

import numpy as np
from scipy import interpolate

from pypeit.core import sampling


def _reference_rectify_image_step(img, col, bpm=None, ocol=None, max_ocol=None,
                                  mask_threshold=0.5):
    """Row-by-row interp1d + Resample reference for rectify_image."""
    _img = np.ma.MaskedArray(img, mask=bpm)
    nrow, ncol = _img.shape
    _ocol = np.arange(col.shape[1]) if ocol is None else np.atleast_1d(ocol)
    _max_ocol = np.amax(_ocol) if max_ocol is None else max_ocol
    out_img = np.zeros((nrow, _max_ocol + 1), dtype=float)
    out_bpm = np.zeros((nrow, _max_ocol + 1), dtype=bool)
    icol = np.arange(ncol)
    for i in range(nrow):
        _icol = interpolate.interp1d(
            col[i, :], _ocol, copy=False, bounds_error=False,
            fill_value='extrapolate', assume_sorted=True
        )(icol)
        r = sampling.Resample(
            _img[i, :], x=_icol, newRange=[0, _max_ocol], newpix=_max_ocol + 1,
            newLog=False, conserve=True
        )
        out_img[i, :] = r.outy
        out_bpm[i, :] = r.outf < mask_threshold
    return out_img, out_bpm


def test_rectify_image_step_parity():
    rng = np.random.default_rng(201)
    nrow, ncol = 64, 96
    img = rng.normal(40.0, 8.0, size=(nrow, ncol))
    bpm = rng.random((nrow, ncol)) < 0.05
    y = np.linspace(-1.0, 1.0, nrow)[:, None]
    x = np.arange(ncol, dtype=float)[None, :]

    # Case 1: curved mapping with masked pixels and default ocol/max_ocol
    col = x * (1.0 + 0.04 * y) + 6.5 * y ** 2 - 2.0 * y + 1.7
    out_img, out_bpm = sampling.rectify_image(img, col, bpm=bpm)
    ref_img, ref_bpm = _reference_rectify_image_step(img, col, bpm=bpm)
    assert np.allclose(out_img, ref_img, rtol=1e-12, atol=1e-12), \
        'Vectorized rectify_image should match row-by-row Resample on curved mapping'
    assert np.array_equal(out_bpm, ref_bpm), \
        'Vectorized rectify_image BPM should match row-by-row Resample on curved mapping'

    # Case 2: compressed output grid (multi-pixel input spans, lo_b > lo_a + 1)
    # with custom ocol and explicit max_ocol
    ocol_comp = np.arange(0, 48, 2)
    col_comp = np.linspace(0.0, ncol - 1.0, ocol_comp.size)[None, :] + 1.5 * y
    out_c, bpm_c = sampling.rectify_image(
        img, col_comp, bpm=bpm, ocol=ocol_comp, max_ocol=40, mask_threshold=0.4
    )
    ref_c, ref_bpm_c = _reference_rectify_image_step(
        img, col_comp, bpm=bpm, ocol=ocol_comp, max_ocol=40, mask_threshold=0.4
    )
    assert np.allclose(out_c, ref_c, rtol=1e-12, atol=1e-12), \
        'Vectorized rectify_image should match Resample when output bins span >2 input pixels'
    assert np.array_equal(bpm_c, ref_bpm_c), \
        'Vectorized rectify_image BPM should match Resample on compressed output grid'

    # Case 3: unmasked input (bpm=None)
    out_u, bpm_u = sampling.rectify_image(img, col)
    ref_u, ref_bpm_u = _reference_rectify_image_step(img, col)
    assert np.allclose(out_u, ref_u, rtol=1e-12, atol=1e-12), \
        'Vectorized rectify_image should match Resample when bpm is None'
    assert np.array_equal(bpm_u, ref_bpm_u), \
        'Vectorized rectify_image BPM should match Resample when bpm is None'
