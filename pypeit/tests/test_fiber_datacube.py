"""
Module to run tests on fiber-IFU datacube spatial interpolation and subpixellate validation.
"""

import numpy as np
import pytest
from scipy.interpolate import griddata
from scipy.spatial import QhullError

from pypeit import PypeItError
from pypeit.core import datacube
from pypeit.tests.test_datacube import (
    _make_synthetic_frame_wcs,
    _make_synthetic_three_slit_detector
)


@pytest.mark.parametrize('method', ['linear', 'nearest', 'cubic'])
def test_interpolate_fiber_cube_parity(method):
    rng = np.random.default_rng(501)
    n_fibers, n_wave = 60, 25
    points = rng.uniform(-5.0, 5.0, size=(n_fibers, 2))
    # Place 5 collinear fibers at indices 0..4 to trigger QhullError when only they are valid
    points[:5, 0] = np.linspace(-2.0, 2.0, 5)
    points[:5, 1] = 1.5

    x_grid = np.linspace(-5.5, 5.5, 15)
    y_grid = np.linspace(-5.5, 5.5, 13)
    grid_x, grid_y = np.meshgrid(x_grid, y_grid, indexing='ij')

    flux = rng.normal(50.0, 10.0, size=(n_fibers, n_wave))
    ivar = rng.uniform(0.2, 3.0, size=(n_fibers, n_wave))
    # Slice 0: fewer than 4 valid fibers -> skipped (zeros)
    flux[3:, 0] = 0.0
    ivar[3:, 0] = 0.0
    # Slice 1: only the 5 collinear fibers valid -> QhullError fallback to nearest
    flux[5:, 1] = 0.0
    ivar[5:, 1] = 0.0
    # Slice 2: valid flux but zero ivar -> var_cube stays zero
    ivar[:, 2] = 0.0
    # Slices 3..5: distinct dropout masks; slices 6..24 share full mask
    for k in range(3, 6):
        drop = rng.choice(n_fibers, size=6, replace=False)
        flux[drop, k] = 0.0
        ivar[drop, k] = 0.0

    cube, var_cube = datacube._interpolate_fiber_cube(
        points, flux, ivar, grid_x, grid_y, method
    )

    ref_cube = np.zeros_like(cube)
    ref_var = np.zeros_like(var_cube)
    for k in range(n_wave):
        f_sl = flux[:, k]
        iv_sl = ivar[:, k]
        good = (f_sl != 0) | (iv_sl > 0)
        if np.sum(good) < 4:
            continue
        try:
            ref_cube[:, :, k] = griddata(
                points[good], f_sl[good], (grid_x, grid_y), method=method, fill_value=0.0
            )
        except QhullError:
            ref_cube[:, :, k] = griddata(
                points[good], f_sl[good], (grid_x, grid_y), method='nearest', fill_value=0.0
            )
        v_sl = np.divide(1.0, iv_sl, out=np.zeros_like(iv_sl), where=iv_sl > 0)
        if np.any(v_sl[good] > 0):
            try:
                ref_var[:, :, k] = griddata(
                    points[good], v_sl[good], (grid_x, grid_y), method=method, fill_value=0.0
                )
            except QhullError:
                ref_var[:, :, k] = griddata(
                    points[good], v_sl[good], (grid_x, grid_y), method='nearest', fill_value=0.0
                )

    assert np.allclose(cube, ref_cube, rtol=1e-6, atol=1e-6), \
        f'Grouped _interpolate_fiber_cube flux should match per-slice griddata ({method})'
    assert np.allclose(var_cube, ref_var, rtol=1e-6, atol=1e-6), \
        f'Grouped _interpolate_fiber_cube variance should match per-slice griddata ({method})'


def test_subpixellate_masked_slit_raises():
    slits, tilts, astrom_trans, _, _, _, wave_img, wave0, dwv, _, _ = (
        _make_synthetic_three_slit_detector()
    )
    slitid_img = slits.slit_img(pad=0)
    slitid_img[slitid_img < 0] = 0
    frame_wcs = _make_synthetic_frame_wcs(150.0, 10.0, wave0, dwv)
    raimg, decimg, _ = slits.get_radec_image(frame_wcs, astrom_trans, tilts)
    cube_wcs, voxedges, _ = datacube.create_wcs(
        raimg, decimg, wave_img, slitid_img, 0.35 / 3600.0, 1.3
    )
    slits.mask[1] = 1
    sci_img = np.ones_like(wave_img)
    with pytest.raises(PypeItError, match='is masked'):
        datacube.subpixellate(
            cube_wcs, voxedges, sci_img, sci_img, wave_img, slitid_img, sci_img,
            frame_wcs, tilts, slits, astrom_trans, all_dar=None, ra_offset=0.0,
            dec_offset=0.0, spec_subpixel=1, spat_subpixel=1, slice_subpixel=1,
            correct_dar=False
        )
