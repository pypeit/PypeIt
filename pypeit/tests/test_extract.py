"""
Unit tests for :mod:`pypeit.core.extract`.
"""

import numpy as np
import pytest

from pypeit.core import extract, procimg
from pypeit.core.moment import moment1d


def _synthetic_scene(nspec=80, nspat=64, seed=42):
    rng = np.random.default_rng(seed)
    spec = np.arange(nspec)
    spat = np.arange(nspat)
    skyimg = 20.0 + 0.05 * spec[:,None] + rng.normal(scale=0.5, size=(nspec, nspat))
    imgminsky = rng.normal(scale=1.0, size=(nspec, nspat))
    base_var = 4.0 + rng.uniform(0.0, 1.0, size=(nspec, nspat))
    ivar = 1.0 / (base_var + np.maximum(skyimg, 0.0))
    mask = rng.random((nspec, nspat)) > 0.05
    waveimg = 4000.0 + 1.5 * spec[:,None] + 0.02 * spat[None,:]
    fwhmimg = np.full((nspec, nspat), 2.8)
    flatimg = 1.0 + 0.05 * np.sin(spec[:,None] / 10.0) * np.ones((1, nspat))
    count_scale = 1.0 + 0.1 * rng.random((nspec, nspat))
    return imgminsky, ivar, mask, waveimg, skyimg, fwhmimg, flatimg, base_var, count_scale


@pytest.mark.parametrize('center_offset', [30.3, 1.2, 62.7, -15.0, 80.0])
def test_extract_boxcar_matches_full_image(center_offset):
    nspec, nspat = 80, 64
    imgminsky, ivar, mask, waveimg, skyimg, fwhmimg, flatimg, base_var, count_scale = (
        _synthetic_scene(nspec=nspec, nspat=nspat, seed=1)
    )
    spec = np.arange(nspec)
    trace_spat = center_offset + 1.8 * np.sin(spec / 20.0)
    box_radius = 3.25
    # Force fallback wavelength interpolation on a few rows
    mask[10:13,:] = False

    got = extract.extract_boxcar(
        box_radius, trace_spat, imgminsky, ivar, mask, waveimg, skyimg,
        fwhmimg=fwhmimg, flatimg=None if center_offset < 0 or center_offset >= nspat else flatimg,
        base_var=base_var, count_scale=count_scale, noise_floor=0.01
    )

    # Reference: run extract_boxcar with full-width slice disabled via helper check
    var_no = procimg.variance_model(
        base_var, counts=skyimg, count_scale=count_scale, noise_floor=0.01
    )
    flux_ref = moment1d(imgminsky * mask, trace_spat, 2 * box_radius, row=spec)[0]
    box_denom = moment1d(waveimg * mask > 0.0, trace_spat, 2 * box_radius, row=spec)[0]
    wave_ref = moment1d(waveimg * mask, trace_spat, 2 * box_radius, row=spec)[0] / (
        box_denom + (box_denom == 0.0)
    )
    varimg = 1.0 / (ivar + (ivar == 0.0))
    var_ref = moment1d(varimg * mask, trace_spat, 2 * box_radius, row=spec)[0]
    nvar_ref = moment1d(var_no * mask, trace_spat, 2 * box_radius, row=spec)[0]
    sky_ref = moment1d(skyimg * mask, trace_spat, 2 * box_radius, row=spec)[0]
    pixtot = moment1d(ivar * 0 + 1.0, trace_spat, 2 * box_radius, row=spec)[0]
    pixmsk = moment1d(ivar * mask == 0.0, trace_spat, 2 * box_radius, row=spec)[0]
    mask_ref = (pixmsk != pixtot) & np.isfinite(wave_ref) & (wave_ref > 0.0)
    bad_ref = (wave_ref <= 0.0) | np.logical_not(np.isfinite(wave_ref)) | (box_denom == 0.0)
    if bad_ref.any():
        bd = moment1d(waveimg > 0.0, trace_spat, 2 * box_radius, row=spec)[0]
        wn = moment1d(waveimg, trace_spat, 2 * box_radius, row=spec)[0] / (bd + (bd == 0.0))
        wave_ref[bad_ref] = wn[bad_ref]

    assert np.array_equal(got[0], wave_ref), \
        f'Cropped extract_boxcar wave differs for center={center_offset}'
    assert np.array_equal(got[1], flux_ref * mask_ref), \
        f'Cropped extract_boxcar flux differs for center={center_offset}'
    assert np.array_equal(got[5], mask_ref * np.logical_not(bad_ref)), \
        f'Cropped extract_boxcar mask differs for center={center_offset}'
    assert np.array_equal(got[8], sky_ref), \
        f'Cropped extract_boxcar sky differs for center={center_offset}'
    assert np.array_equal(got[10], pixtot - pixmsk), \
        f'Cropped extract_boxcar npix differs for center={center_offset}'
    nivar_ref = 1.0 / (nvar_ref + (nvar_ref == 0.0)) * mask_ref * np.logical_not(bad_ref)
    assert np.array_equal(got[4], nivar_ref), \
        f'Cropped extract_boxcar nivar differs for center={center_offset}'
    ivar_ref = 1.0 / (var_ref + (var_ref == 0.0)) * mask_ref * np.logical_not(bad_ref)
    assert np.array_equal(got[2], ivar_ref), \
        f'Cropped extract_boxcar ivar differs for center={center_offset}'


def test_extract_optimal_matches_cropped_inputs():
    nspec, nspat = 80, 64
    imgminsky, ivar, mask, waveimg, skyimg, fwhmimg, flatimg, base_var, count_scale = (
        _synthetic_scene(nspec=nspec, nspat=nspat, seed=2)
    )
    spec = np.arange(nspec)
    spat = np.arange(nspat)
    trace_spat = 32.0 + 2.0 * np.sin(spec / 15.0)
    oprof = np.exp(-0.5 * ((spat[None,:] - trace_spat[:,None]) / 1.5)**2)
    oprof[np.abs(spat[None,:] - trace_spat[:,None]) > 6.0] = 0.0
    oprof /= np.sum(oprof, axis=1, keepdims=True)
    thismask = np.abs(spat[None,:] - trace_spat[:,None]) <= 10.0

    # Full-detector call vs pre-cropped call covering the exact same profile support
    full_res = extract.extract_optimal(
        imgminsky, ivar, mask, waveimg, skyimg, thismask, oprof,
        fwhmimg=fwhmimg, flatimg=flatimg, base_var=base_var,
        count_scale=count_scale, noise_floor=0.01, box_radius=3.0,
        trace_spec=spec, trace_spat=trace_spat
    )
    cols = slice(20, 45)
    crop_res = extract.extract_optimal(
        imgminsky[:,cols], ivar[:,cols], mask[:,cols], waveimg[:,cols],
        skyimg[:,cols], thismask[:,cols], oprof[:,cols],
        fwhmimg=fwhmimg[:,cols], flatimg=flatimg[:,cols], base_var=base_var[:,cols],
        count_scale=count_scale[:,cols], noise_floor=0.01, box_radius=3.0,
        trace_spec=spec, trace_spat=trace_spat - cols.start
    )

    for idx, (a, b) in enumerate(zip(full_res, crop_res)):
        assert np.array_equal(a, b), f'extract_optimal output {idx} differs when cropped'

    # All-zero profile must return 12 Nones
    empty_res = extract.extract_optimal(
        imgminsky, ivar, mask, waveimg, skyimg, thismask, np.zeros_like(oprof)
    )
    assert all(item is None for item in empty_res), \
        'All-zero profile must return 12 Nones'


def test_extract_asym_boxcar_matches_moment1d():
    nspec, nspat = 60, 50
    imgminsky, ivar, mask, _, _, _, _, _, _ = _synthetic_scene(nspec=nspec, nspat=nspat, seed=3)
    spec = np.arange(nspec)
    left = 18.2 + 1.5 * (spec / nspec)
    right = 26.7 + 1.5 * (spec / nspec)

    flux, gpm_box, npix, ivar_out = extract.extract_asym_boxcar(
        imgminsky, left, right, ivar=ivar, gpm=mask
    )

    center = (left + right) / 2.0
    width = right - left
    flux_ref = moment1d(imgminsky * mask, center, width)[0]
    pixtot = moment1d(imgminsky * 0 + 1.0, center, width)[0]
    pixmsk = moment1d(ivar * mask == 0.0, center, width)[0]
    gpm_ref = pixmsk != pixtot
    var_ref = moment1d((1.0 / (ivar + (ivar == 0.0))) * mask, center, width)[0]
    ivar_ref = (1.0 / (var_ref + (var_ref == 0.0))) * gpm_ref

    assert np.array_equal(flux, flux_ref * gpm_ref), 'extract_asym_boxcar flux mismatch'
    assert np.array_equal(gpm_box, gpm_ref), 'extract_asym_boxcar gpm mismatch'
    assert np.array_equal(npix, pixtot - pixmsk), 'extract_asym_boxcar npix mismatch'
    assert np.array_equal(ivar_out, ivar_ref), 'extract_asym_boxcar ivar mismatch'
