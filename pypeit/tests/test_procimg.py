"""
Module to run tests on core.procimg functions.
"""
import os

from IPython import embed

import numpy as np
import scipy.stats

from astropy.convolution import convolve

from pypeit.core import procimg
from pypeit import utils

def test_replace_columns():
    y = np.zeros((10,3), dtype=float)
    y[:,2] = 2
    bad_col = np.array([False, True, False])
    assert np.array_equal(procimg.replace_columns(y, bad_col, copy=True, replace_with='mean'),
                          procimg.replace_columns(y, bad_col, copy=True, replace_with='linear')), \
                'Interpolation and mean should provide the same result.'

    bad_col = np.array([False, True, True])
    assert np.array_equal(procimg.replace_columns(y, bad_col, copy=True, replace_with='mean'),
                          np.zeros_like(y)), 'Should set everything to 0.'

    bad_col = np.array([True, True, False])
    assert np.array_equal(procimg.replace_columns(y, bad_col, copy=True, replace_with='mean'),
                          np.full_like(y, 2)), 'Should set everything to 2.'

    y = np.zeros((10,4), dtype=float)
    y[:,3] = 3
    bad_col = np.array([False, True, True, False])
    assert np.array_equal(procimg.replace_columns(y, bad_col, copy=True, replace_with='linear'),
                          np.repeat(np.arange(4),10).reshape(4,10).T), \
                'Interpolation failed.'

def test_rn2_frame():
    # Bogus image
    datasec = np.ones((10,10), dtype=int)
    datasec[5:] = 2

    rn = np.array([2.5, 3.5])
    gain = np.array([1.2, 1.5])

    rnvar = procimg.rn2_frame(datasec, rn, digitization=False)
    assert rnvar.shape == datasec.shape, 'Shape mismatch'
    assert np.array_equal(np.unique(rnvar), rn**2), 'Bad RN variance calculation'

    rnvar = procimg.rn2_frame(datasec, rn, units='ADU', gain=gain, digitization=False)
    assert np.allclose(np.unique(rnvar), (rn/gain)**2), 'Bad RN variance calculation'


def test_sub_overscan():
    datasec = np.zeros((10,10), dtype=int)
    datasec[:5,:-3] = 1 
    datasec[5:,:-3] = 2 

    oscan = np.zeros((10,10), dtype=int)
    oscan[:5,-3:] = 1 
    oscan[5:,-3:] = 2 

    raw = np.zeros((10,10), dtype=float)
    raw[datasec == 1] = 10.
    raw[datasec == 2] = 20.
    raw[oscan == 1] = 9.
    raw[oscan == 2] = 19.

    raw_sub, _ = procimg.subtract_overscan(raw, datasec, oscan, method='median')
    assert np.array_equal(raw_sub[datasec > 0], np.ones(np.sum(datasec > 0), dtype=float)), \
            'Bad overscan subtraction'

    var = np.ones((10,10), dtype=float)
    raw_sub, var_sub = procimg.subtract_overscan(raw, datasec, oscan, method='median', var=var)
    assert np.array_equal(var_sub[datasec > 0],
                          np.full(np.sum(datasec > 0), np.pi/2/15, dtype=float)), \
            'Bad variance calculation'

def test_trim():
    datasec = np.zeros((10,10), dtype=int)
    datasec[:5,:-3] = 1 
    datasec[5:,:-3] = 2 

    _datasec = procimg.trim_frame(datasec, datasec < 1)
    assert _datasec.shape == (10,7), 'Trimming error'
    assert np.array_equal(datasec[datasec > 0], _datasec.flat), 'Values changed'


def test_var_model():
    # Bogus image
    datasec = np.ones((10,10), dtype=int)
    datasec[5:] = 2

    rn = np.array([2.5, 3.5])

    rnvar = procimg.rn2_frame(datasec, rn)

    assert np.array_equal(rnvar, procimg.base_variance(rnvar)), \
        'Variance model with only rnvar is just rnvar'

    counts = np.full(rnvar.shape, 10., dtype=float)

    assert np.array_equal(rnvar, procimg.variance_model(rnvar)), \
        'Variance model should just return input if no optional parameters are provided.'

    base = procimg.base_variance(rnvar, darkcurr=10.)
    base_t = procimg.base_variance(rnvar, darkcurr=5., exptime=2.*3600)

    assert np.all(procimg.variance_model(rnvar, counts=counts) > rnvar), \
        'Shot noise should increase the variance'
    assert np.all(procimg.variance_model(base, counts=counts) > base), \
        'Shot noise should increase the variance'
    assert np.array_equal(
                procimg.variance_model(base, counts=counts),
                procimg.variance_model(base_t, counts=counts)), \
        'Dark current should be equivalent'
    assert np.all(procimg.base_variance(rnvar, proc_var=10.) > rnvar), \
        'Processing variance should increase the total variance'

    assert np.all(procimg.variance_model(rnvar, counts=counts, count_scale=0.5) <
                  procimg.variance_model(rnvar, counts=counts)), \
        'Scaling should have decreased the noise.'

    assert np.all(procimg.variance_model(rnvar, counts=counts, noise_floor=0.1) > rnvar), \
        'Noise floor should have increased the variance.'


def test_grow_mask():
    mask = np.zeros((9,9), dtype=bool)
    mask[4,4] = True
    grw_msk = procimg.grow_mask(mask, 2.)
    _grw_msk = np.zeros((9,9), dtype=bool)
    _grw_msk[3:-3,3] = True
    _grw_msk[2:-2,4] = True
    _grw_msk[3:-3,5] = True
    _grw_msk[3,3:-3] = True
    _grw_msk[4,2:-2] = True
    _grw_msk[5,3:-3] = True
    assert np.array_equal(grw_msk, _grw_msk), 'Bad mask growth'


def test_boxcar():
    a = np.arange(100).reshape(10,10).astype(float)
    arep = procimg.boxcar_replicate(a, 2)
    assert np.array_equal(procimg.boxcar_average(arep, 2), a), 'Bad replicate/average'
    assert np.array_equal(utils.rebinND(arep, a.shape), a), 'Bad replicate/rebin'


def test_lacosmic_spatial_median_residual():
    """Diagonal CR trail must be flagged without harming horizontal arc lines."""
    rng = np.random.default_rng(7)
    image = 10.0 + rng.normal(scale=1.0, size=(120, 160))
    image[35, :] += 500.0
    image[85, :] += 300.0
    xs = np.arange(20, 135)
    ys = np.rint(15 + 0.48 * xs).astype(int)
    image[ys, xs] += 1000.0

    crmask = procimg.lacosmic_spatial_median_residual(
        image, median_width=51,
        sigclip=10.0, sigfrac=0.3, objlim=0.0,
        remove_compact_obj=False, maxiter=2, grow=2.0,
    )

    # Most of the diagonal trail must be flagged.
    assert crmask[ys, xs].mean() > 0.5, 'Diagonal CR trail not detected.'

    # The bulk of each bright arc row must remain unflagged -- the point of
    # subtracting the row-local median is to leave arc lines intact.
    for row in (35, 85):
        unflagged_frac = float((~crmask[row]).mean())
        assert unflagged_frac > 0.9, \
            f'Arc row {row} over-flagged: only {unflagged_frac:.1%} unflagged'


def test_lacosmic_spatial_median_residual_disabled():
    """median_width <= 1 returns an empty mask."""
    rng = np.random.default_rng(0)
    image = rng.normal(size=(20, 30))
    crmask = procimg.lacosmic_spatial_median_residual(image, median_width=1)
    assert not np.any(crmask)
    assert crmask.shape == image.shape



def test_excess_variance():
    rng = np.random.default_rng(seed=7)
    npix = 200000
    # Model variance that varies across the pixels, with a constant excess
    var = rng.uniform(low=4., high=16., size=npix)
    true_excess = 6.
    data = rng.normal(scale=np.sqrt(var + true_excess))
    excess = procimg.excess_variance(data, var)
    assert np.isclose(excess, true_excess, rtol=0.05), \
        'The measured excess variance should match the variance missing from the model.'

    # Outliers (e.g., cosmic rays) should not affect the robust measurement
    _data = data.copy()
    _data[:500] = 1e4
    assert np.isclose(procimg.excess_variance(_data, var), true_excess, rtol=0.05), \
        'A small fraction of outliers should not change the excess variance.'


def test_excess_variance_none():
    rng = np.random.default_rng(seed=8)
    var = np.full(100000, 9., dtype=float)
    # Model variance larger than the true variance: the model is not reduced
    data = rng.normal(scale=2., size=var.size)
    assert procimg.excess_variance(data, var) == 0., \
        'If the model variance is already large enough, no excess should be added.'


def test_excess_variance_zero_mad():
    rng = np.random.default_rng(seed=10)
    var = rng.uniform(low=0.01, high=1., size=10000)
    data = rng.normal(loc=5., size=var.size)
    # More than half of the values are identical, so their robust standard
    # deviation is 0, while the normalized residuals still have a large
    # spread: the initial upper bound of the search must still be positive.
    data[:6000] = 5.
    assert scipy.stats.median_abs_deviation(data) == 0., \
        'The test data should have a median absolute deviation of 0.'
    excess = procimg.excess_variance(data, var)
    assert excess > 0, 'An excess variance should be measured.'
    chi = data / np.sqrt(var + excess)
    assert np.isclose(scipy.stats.median_abs_deviation(chi, scale='normal'), 1., rtol=1e-4), \
        'The excess variance should make the robust standard deviation of the residuals unity.'


def test_signal_free_pixels():
    rng = np.random.default_rng(seed=9)
    image = rng.normal(scale=0.1, size=(200, 200))
    # A bright "slit" and a masked column
    image[:, 90:110] += 10.
    gpm = np.ones(image.shape, dtype=bool)
    gpm[:, 50] = False
    free = procimg.signal_free_pixels(image, gpm, 0.5, box=15, edge=16)
    assert not np.any(free[:, 83:117]), \
        'Pixels on or near the illuminated region should not be selected.'
    assert not np.any(free[:, 50]), 'Masked pixels should not be selected.'
    assert not np.any(free[:16]) and not np.any(free[:, -16:]), \
        'Pixels near the image edges should not be selected.'
    assert np.all(free[16:-16, 20:50]), 'Pixels far from the signal should be selected.'

    # The masked pixels must not dilute the smoothed value: next to a large
    # masked region, pixels at a uniform level above the threshold are not
    # selected.
    image = np.full((200, 200), 0.6)
    gpm = np.ones(image.shape, dtype=bool)
    gpm[:, :100] = False
    free = procimg.signal_free_pixels(image, gpm, 0.5, box=15, edge=16)
    assert not np.any(free), \
        'Pixels above the threshold should not be selected next to masked pixels.'
