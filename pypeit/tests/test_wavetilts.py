"""
Module to run tests on WaveTilts and BuildWaveTilts classes
Requires files in Development suite and an Environmental variable
"""
from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage

from pypeit.tests.tstutils import data_output_path
from pypeit import PypeItDataModelError
from pypeit import slittrace
from pypeit import wavetilts
from pypeit.core import tracewave
from pypeit.images.buildimage import TiltImage


# Test WaveTilts
def test_wavetilts():

    instant_dict = dict(coeffs=np.ones((6,4,1)),
                        nslit=1,
                        spat_order=np.array([3]),
                        spec_order=np.array([5]),
                        spat_id=np.array([150]),
                        func2d='legendre2d')

    wvtilts = wavetilts.WaveTilts(**instant_dict)
    wvtilts.set_paths(data_output_path(''), 'A', '1', 'DET01')
    # I/O
    ofile = Path(wvtilts.get_path()).absolute()
    wvtilts.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'

    _wvtilts = wavetilts.WaveTilts.from_file(ofile)

    # Test
    for key in instant_dict.keys():
        if isinstance(instant_dict[key], np.ndarray):
            assert np.array_equal(wvtilts[key],_wvtilts[key])
        else:
            assert wvtilts[key] == _wvtilts[key]
    # Write again
    wvtilts.to_file(overwrite=True)
    # Clean-up
    ofile.unlink()


def test_fit2tiltimg_negative_spat_id():
    """
    Regression test: fit2tiltimg must fill slits whose spat_id is negative.

    Echelle edge orders can have a negative spat_id (their spatial position
    extrapolates below the detector edge).  SlitTraceSet.slit_img uses -1 as
    the ONLY off-slit sentinel, so the selection of good slits must test
    against -1 -- not `>= 0`, which would silently drop the negative-spat_id
    order, leave its tilts all zero, and later crash global sky subtraction
    with "Infinities in action matrix".
    """
    nspec, nspat = 100, 40
    # Two slits: one with a negative spat_id (edge order), one positive.
    spat_id = np.array([-12, 150])
    # A gentle spectral ramp so the evaluated tilts vary across the slit
    # (tilts = 0.2 + 0.6 * spec_fraction, within the fit2tilts clamp).
    coeffs = np.zeros((6, 4, 2))
    coeffs[0, 0, :] = 0.5
    coeffs[1, 0, :] = 0.3

    wvtilts = wavetilts.WaveTilts(coeffs=coeffs, nslit=2,
                                  spat_order=np.array([3, 3]),
                                  spec_order=np.array([5, 5]),
                                  spat_id=spat_id, func2d='legendre2d')

    # Build a slitmask: -1 off-slit, spat_id on-slit (mimics slit_img output).
    slitmask = np.full((nspec, nspat), -1, dtype=int)
    slitmask[:, 5:15] = -12
    slitmask[:, 25:35] = 150

    tilts = wvtilts.fit2tiltimg(slitmask)

    neg = slitmask == -12
    pos = slitmask == 150
    # The negative-spat_id slit must be filled with varying (non-zero) tilts,
    # exactly like the positive one.  Under the `>= 0` bug it stays all zero.
    assert np.unique(tilts[neg]).size > 1, \
        'Negative-spat_id slit was not filled (regressed to all-zero tilts)'
    assert not np.allclose(tilts[neg], 0.), \
        'Negative-spat_id slit tilts are all zero'
    assert np.unique(tilts[pos]).size > 1, 'Positive-spat_id slit was not filled'
    # Off-slit pixels remain zero.
    assert np.all(tilts[slitmask == -1] == 0.), 'Off-slit pixels should be zero'


@pytest.mark.parametrize('pad_spec, pad_spat', [(30, 5), (1, 1), (4, 7)])
def test_grow_mask_matches_convolution(pad_spec, pad_spat):
    # A curved slit that reaches the first and last rows, a block in the corner
    # of the image, and an isolated pixel
    nspec, nspat = 150, 90
    spec, spat = np.mgrid[:nspec, :nspat]
    mask = np.absolute(spat - 45 - 8 * (spec / nspec)**2) < 6
    mask[:3,:2] = True
    mask[100,75] = True

    kernel = np.ones((2*pad_spec, 2*pad_spat)) / float(4*pad_spec*pad_spat)
    expected = ndimage.convolve(mask.astype(float), kernel, mode='nearest') > 0.
    grown = tracewave._grow_mask(mask, pad_spec, pad_spat)

    assert grown.dtype == bool, 'the grown mask must be boolean'
    assert np.sum(grown) > np.sum(mask), 'the mask must grow'
    assert np.array_equal(grown, expected), \
        'the grown mask must be identical to the thresholded convolution'


def test_fit2tiltimg_matches_fit2tilts():
    nspec, nspat = 64, 50
    coeffs = np.zeros((2, 2, 2))
    coeffs[1, 0, 0] = 1.0
    coeffs[0, 1, 0] = 0.015
    coeffs[1, 0, 1] = 0.98
    coeffs[0, 1, 1] = -0.02
    wvtilts = wavetilts.WaveTilts(
        nslit=2,
        coeffs=coeffs,
        spat_id=np.array([-12, 35]),
        func2d='legendre2d',
        spat_order=np.array([1, 1]),
        spec_order=np.array([1, 1])
    )
    slitmask = np.full((nspec, nspat), -1, dtype=int)
    slitmask[3:60, 4:16] = -12
    slitmask[1:63, 28:44] = 35

    got = wvtilts.fit2tiltimg(slitmask, flexure=0.75)

    expected = np.zeros_like(slitmask, dtype=float)
    for slit_idx, slit_spat in enumerate(wvtilts.spat_id):
        mask = slitmask == slit_spat
        expected[mask] = tracewave.fit2tilts(
            slitmask.shape, coeffs[:,:,slit_idx], 'legendre2d',
            spat_shift=-0.75, slit_mask=mask
        )[mask]

    assert np.array_equal(got, expected), \
        'fit2tiltimg must match per-slit fit2tilts bit-for-bit'


def test_ginga_products(tmp_path, monkeypatch):
    nspec, nspat = 50, 60
    rng = np.random.default_rng(seed=42)
    tiltimg = TiltImage(rng.normal(size=(nspec, nspat)), PYP_SPEC='dummy')
    tiltimg.set_paths(str(tmp_path), 'A', '1', 'DET01')
    tiltimg.to_file()
    edges = np.full((nspec, 1), 10.)
    slits = slittrace.SlitTraceSet(
        edges, edges + 20., 'MultiSlit', nspat=nspat, PYP_SPEC='dummy'
    )
    slits.set_paths(str(tmp_path), 'A', '1', 'DET01')
    slits.to_file()
    tilts = wavetilts.WaveTilts(
        coeffs=np.ones((6,4,1)), nslit=1, spat_order=np.array([3]), spec_order=np.array([5]),
        spat_id=slits.spat_id, func2d='legendre2d',
        slits_filename=Path(slits.get_path()).name,
        tiltimg_filename=Path(tiltimg.get_path()).name
    )
    tilts.calib_key = tiltimg.calib_key

    data = tilts.ginga_products(calib_dir=tmp_path)
    assert np.allclose(data.left, edges) and np.allclose(data.right, edges + 20.), \
        'The slit edges should be shown'
    assert np.array_equal(data.slit_ids, slits.spat_id), 'The slits should have their IDs'
    assert np.all(data.image[:,:9] == 0.), 'The image should be masked outside the slits'

    # A Slits file written by a different version of PypeIt
    def fail(*args, **kwargs):
        raise PypeItDataModelError('wrong version')

    monkeypatch.setattr(slittrace.SlitTraceSet, 'from_file', fail)
    data = tilts.ginga_products(calib_dir=tmp_path)
    assert data.left is None and data.right is None and data.slit_ids is None, \
        'The tilts should be shown without the slits if these cannot be read'
    assert np.array_equal(data.image, tiltimg.image), 'The image should not be masked'
