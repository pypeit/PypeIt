"""Module to run tests on methods in utils.py"""

import json
import gzip
import os
import pathlib

from IPython import embed

import pytest
import yaml
import numpy as np
from scipy import signal
from scipy.interpolate import interp1d

from pypeit import utils
from pypeit.core import skysub
from pypeit import log
from pypeit.tests.tstutils import data_output_path
from pypeit import io


# Move this to tstutils?
def _cleanup_file(path):
    try:
        path.unlink()
    except Exception:
        pass


def test_inverse():
    """ Run the parameter setup script
    """
    x = np.array([-1.0, -0.1, 0.0, 0.1, 1.0])
    res = utils.inverse(x)
    assert np.array_equal(res, np.array([0.0, 0.0, 0.0, 10.0, 1.0]))
    assert np.array_equal(utils.inverse(res), np.array([0.0, 0.0, 0.0, 0.1, 1.0]))


def test_nearest_unmasked():
    arr = np.ma.MaskedArray(np.arange(10))
    arr[3] = np.ma.masked
    arr[8] = np.ma.masked
    nearest = utils.nearest_unmasked(arr)
    assert np.array_equal(nearest, np.array([1, 0, 1, 2, 5, 4, 5, 6, 7, 7])), \
            'Closest indices did not match expected result'
    assert np.array_equal(nearest, utils.nearest_unmasked(arr, use_indices=True)), \
            'Result should be independent of use_indices for this array' 


def test_boxcar_smooth_rows():
    # Build a test image ...
    nrows = 31
    ncols = 11
    nave = 11
    img = np.zeros((nrows,ncols), dtype=float)
    img[nrows//2-3:nrows//2+4,:] = 1.
    img[0,:] = 1.
    img[-1,:] = 1.
    # ... and a good pixel mask
    gpm = np.ones(img.shape, dtype=float)
    gpm[nrows//2,:] = 0.

    # Use the function both without ...
    smimg = utils.boxcar_smooth_rows(img, nave)
    # ... and with the mask
    smmimg = utils.boxcar_smooth_rows(img, nave, wgt=gpm)

    # Setup for a brute-force calculation
    #   - Image with repeated rows
    _img = np.zeros((nrows+2*nave,ncols), dtype=float)
    _img[nave:nrows+nave,:] = img
    _img[:nave,:] = img[0,None,:]
    _img[nrows+nave:,:] = img[-1,None,:]
    #   - good pixel mask
    _gpm = np.zeros((nrows+2*nave,ncols), dtype=float)
    _gpm[nave:nrows+nave,:] = gpm
    _gpm[:nave,:] = gpm[0,None,:]
    _gpm[nrows+nave:,:] = gpm[-1,None,:]
    #   - weighted image
    _wimg = _gpm * _img
    #   - image used for averaging
    left = np.arange(nrows+nave)
    right = np.arange(nrows+nave)+nave
    pix = np.arange(nrows+2*nave)
    avg = (pix[:,None] >= left[None,:]) & (pix[:,None] < right[None,:])

    # Perform a brute-force calculation w/ and w/o the gpm
    _smimg = np.zeros(img.shape, dtype=float)
    _smmimg = np.zeros(img.shape, dtype=float)
    for j in range(ncols):
        m = np.sum(avg * _img[:,None,j], axis=0)/nave
        _smimg[:,j] = m[nave//2+1:-nave//2+1]

        m = np.sum(avg * _wimg[:,None,j], axis=0)/np.sum(avg * _gpm[:,None,j], axis=0)
        _smmimg[:,j] = m[nave//2+1:-nave//2+1]

    # Should be the same within the numerical precision.  Test here is
    # much larger than that.
    assert np.allclose(smimg, _smimg), 'Difference with brute-force approach unmasked.'
    assert np.allclose(smmimg, _smmimg), 'Difference with brute-force approach masked.'



def test_yamlify():
    """ This tests the yamlify method and also the approach to 
    writing and reading the Setup block of PypeIt"""

    obj = {'Setup A': dict(a=np.float64(1.), b=np.str_('acb'), amp=np.str_('SINGLE:B'),
                           datasec='[2:23,:2048]', time='12:30:00', d=dict(c=np.int64(3)))}

    # Write and read the object as done for the setup block of a PypeIt file
    sdict = yaml.safe_load(yaml.dump(utils.yamlify(obj)))

    # Values with colons must not gain quotes (Issue #2099)
    assert sdict == {'Setup A': dict(a=1., b='acb', amp='SINGLE:B', datasec='[2:23,:2048]',
                                     time='12:30:00', d=dict(c=3))}, \
        'yamlify + yaml.dump should round-trip exactly'


def test_add_sub_dict():
    d = {}
    utils.add_sub_dict(d, 'test')
    assert d == {'test': {}}, 'add_sub_dict failure'
    d['test'] = 'this'
    utils.add_sub_dict(d, 'test')
    assert d == {'test': 'this'}, 'add_sub_dict failure'
    utils.add_sub_dict(d, 'and')
    d['and'] = 'that'
    assert d == {'test': 'this', 'and': 'that'}, 'add_sub_dict failure'


def test_recursive_update():
    d = {}
    d['rdx'] = dict(spectrograph='shane_kast_blue')
    u = {}
    u['rdx'] = dict(detnum=3)

    d = utils.recursive_update(d, u)
    assert sorted(list(d['rdx'].keys())) == ['detnum', 'spectrograph'], 'Missing merged keys'


def test_occurrences():
    inparr = np.array([1, 1, 4, 10, 5, 3, 5, 5, 8, 9])
    tstarr = np.array([2, 2, 1,  1, 3, 1, 3, 3, 1, 1])
    outarr = utils.occurrences(inparr)
    assert np.array_equal(outarr, tstarr), 'Occurrences has failed'



def test_radeccoord():
    lcoord = ['J124511+144523', '124511+144523',
                  'J12:45:11+14:45:23', ('12:45:11', '+14:45:23'),
                  ('12:45:11', '14:45:23'), ('12 45 11', '+14 45 23')]
    for radec in lcoord:
        coord = utils.radec_to_coord(radec)
        # Test
        np.testing.assert_allclose(coord.ra.value, 191.2958333333333)
    # List
    coords = utils.radec_to_coord(lcoord)
    assert len(coords) == 6
    # Galactic
    gcoord = utils.radec_to_coord((280.5,-32.9), gal=True) # LMC
    assert np.isclose(gcoord.icrs.ra.value, 80.8456130588062)
    assert np.isclose(gcoord.icrs.dec.value, -69.78267074987376)


def test_loadjson_plain_success():
    data = {"a": 1, "b": "text", "c": [1, 2, 3]}
    fn = pathlib.Path('test_loadjson_plain.json')
    try:
        with open(fn, "wt") as f:
            json.dump(data, f)

        loaded = utils.loadjson(fn)
        assert loaded == data
    finally:
        _cleanup_file(fn)


def test_loadjson_gzip_success():
    data = {"x": 42, "y": "gz"}
    fn = pathlib.Path('test_loadjson.json.gz')
    try:
        # Write gzipped JSON bytes
        with gzip.open(fn, "wb") as f:
            f.write(json.dumps(data).encode("ascii"))

        loaded = utils.loadjson(fn)
        assert loaded == data
    finally:
        _cleanup_file(fn)


def test_loadjson_missing_file():
    fn = pathlib.Path('file_does_not_exist_hopefully.json')
    if fn.exists():
        _cleanup_file(fn)
    with pytest.raises(FileNotFoundError):
        utils.loadjson(fn)


def test_loadjson_invalid_json_plain():
    fn = pathlib.Path('bad_json.json')
    try:
        with open(fn, "wt") as f:
            f.write("this is not json")
        with pytest.raises(json.JSONDecodeError):
            utils.loadjson(fn)
    finally:
        _cleanup_file(fn)


def test_loadjson_invalid_json_gzip():
    fn = pathlib.Path('bad_json.json.gz')
    try:
        # Valid gzip container but content is not JSON
        with gzip.open(fn, "wb") as f:
            f.write(b"not json content")
        with pytest.raises(json.JSONDecodeError):
            utils.loadjson(fn)
    finally:
        _cleanup_file(fn)


def test_loadjson_bad_gzip_container():
    fn = pathlib.Path('not_a_gzip.json.gz')
    try:
        # Create a plain text file with a .gz suffix so gzip reading fails
        with open(fn, "wt") as f:
            f.write("plain text, not gzipped")
        # gzip.BadGzipFile is a subclass of OSError on many Pythons; be permissive
        with pytest.raises(OSError):
            utils.loadjson(fn)
    finally:
        _cleanup_file(fn)


def test_eval_tuple():
    # one tuple
    t = ['(1', '2', '3)']
    assert utils.eval_tuple(t) == [(1,2,3)], 'Bad tuple evaluation'
    # two tuples
    t = ['(1', '2)', '(3', '4)']
    assert utils.eval_tuple(t) == [(1,2),(3,4)], 'Bad tuple evaluation'
    # a tuple with a mix of int and float types
    t = ['(1', '2.3)', '(3', '4)']
    assert utils.eval_tuple(t) == [(1,2.3),(3,4)], 'Bad tuple evaluation'
    # a tuple with a string
    t = ['(1', '2.3)', '(test', '4)']
    assert utils.eval_tuple(t) == [(1, 2.3), ('test', 4)], 'Bad tuple evaluation'


def test_eval_list():
    # one list
    t = ['[1', '2', '3]']
    assert utils.eval_list(t) == [[1,2,3]], 'Bad list evaluation'
    # two lists
    t = ['[1', '2]', '[3', '4]']
    assert utils.eval_list(t) == [[1,2],[3,4]], 'Bad list evaluation'
    # a list with a mix of int and float types
    t = ['[1', '2.3]', '[3', '4]']
    assert utils.eval_list(t) == [[1,2.3],[3,4]], 'Bad list evaluation'
    # a list with a string
    t = ['[1', '2.3]', '[test', '4]']
    assert utils.eval_list(t) == [[1, 2.3], ['test', 4]], 'Bad list evaluation'


def test_init_arg_values():
    class _Holder:
        def __init__(self, a, b=2, big=None):
            args, values = utils.init_arg_values()
            self.d = {k: values[k] for k in args[1:]}

    big = np.zeros(10)
    h = _Holder(1, big=big)
    assert h.d == {'a': 1, 'b': 2, 'big': big}, 'Wrong arguments returned'

    # The returned values must not create a frame -> f_locals -> frame
    # reference cycle (PEP 667), so the instance is freed as soon as its last
    # reference is dropped, without the cyclic garbage collector.
    import gc
    import weakref
    gc.disable()
    try:
        ref = weakref.ref(_Holder(1))
        assert ref() is None, 'Instance kept alive by a reference cycle'
    finally:
        gc.enable()


def test_interp1d_rows():
    rng = np.random.default_rng(1234)
    nrow, n, m = 50, 5, 30
    x = rng.uniform(0., 10., size=(nrow, n))
    y = rng.normal(size=(nrow, n))
    # Includes values outside the range of x, to test the extrapolation
    x_new = rng.uniform(-3., 13., size=(nrow, m))
    x_new[:, 0] = x[:, 2]   # A value equal to one of the abscissae
    result = utils.interp1d_rows(x, y, x_new)
    # The results are identical for SciPy 1.18 and later; SciPy 1.18 changed the
    # arithmetic of interp1d, so they only agree to within rounding errors for
    # earlier versions
    for i in range(nrow):
        expected = interp1d(x[i], y[i], kind='linear', bounds_error=False,
                            fill_value='extrapolate')(x_new[i])
        np.testing.assert_allclose(result[i], expected, rtol=1e-12, atol=1e-12)
    # Integer ordinates are cast to float, as in interp1d
    yint = np.arange(nrow*n).reshape(nrow, n)
    result = utils.interp1d_rows(x, yint, x_new)
    np.testing.assert_allclose(result[3], interp1d(x[3], yint[3], bounds_error=False,
                                                   fill_value='extrapolate')(x_new[3]),
                               rtol=1e-12, atol=1e-12)
    # Exact at the abscissae
    assert np.array_equal(utils.interp1d_rows(x, y, x), y)


def test_convolve_fft_constant_image():
    img = np.ones((40, 5), dtype=float)
    msk = np.zeros((40, 5), dtype=bool)
    msk[10:30, :3] = True
    msk[:, 3] = True
    kern = np.exp(-0.5 * (np.arange(-5, 6) / 2.0) ** 2)
    kern /= np.sum(kern)

    out = utils.convolve_fft(img, kern, msk)
    assert out.shape == img.shape, 'Output shape should match input image shape'
    assert np.allclose(out[msk], 1.0, atol=1e-12), (
        'Constant image should remain 1.0 everywhere inside the good-pixel mask, '
        'including slit and spectral edges'
    )
    assert np.all(out[:, 4] == 0.0), 'Fully masked column should be zero'


@pytest.mark.parametrize(
    'nspec,nspat,kernsize,as_2d',
    [(40, 6, 11, False), (40, 6, 10, False), (15, 4, 21, False), (32, 5, 9, True)]
)
def test_convolve_fft_matches_direct(nspec, nspat, kernsize, as_2d):
    rng = np.random.default_rng(12345)
    img = rng.normal(loc=100.0, scale=20.0, size=(nspec, nspat))
    msk = np.zeros((nspec, nspat), dtype=bool)
    msk[5:nspec - 4, :nspat - 1] = True
    msk[nspec // 2, 0] = False
    msk[0, 1] = True
    msk[-1, 2] = True
    # Contaminate masked pixels to ensure they never leak into unmasked pixels
    img[~msk] = 1e6

    kern = np.exp(-0.5 * ((np.arange(kernsize) - kernsize * 0.35) / 2.5) ** 2)
    kern_in = kern.reshape((kernsize, 1)) if as_2d else kern

    out = utils.convolve_fft(img, kern_in, msk)

    kern_col = kern.reshape((kernsize, 1))
    img_masked = np.where(msk, img, 0.0)
    num_ref = signal.convolve(img_masked, kern_col, mode='same', method='direct')
    den_ref = signal.convolve(msk.astype(float), kern_col, mode='same', method='direct')
    tol = 1e-12 * np.sum(np.abs(kern_col))
    ref = np.divide(num_ref, den_ref, out=np.zeros_like(num_ref), where=np.abs(den_ref) > tol)

    assert np.all(np.isfinite(out)), 'Output should contain no NaNs or infinities'
    assert np.allclose(out[msk], ref[msk], rtol=1e-10, atol=1e-10), (
        'Unmasked pixels should match direct normalized masked convolution'
    )
    assert np.allclose(out, ref, rtol=1e-7, atol=1e-7), (
        'Full output should match direct normalized masked convolution'
    )


def test_convolve_fft_empty_mask_and_zero_kernel():
    img = np.ones((20, 4), dtype=float)
    kern = np.ones(5, dtype=float) / 5.0

    out_empty = utils.convolve_fft(img, kern, np.zeros((20, 4), dtype=bool))
    assert np.array_equal(out_empty, np.zeros_like(img)), (
        'All-False mask should produce all zeros without NaNs'
    )

    out_zero = utils.convolve_fft(img, np.zeros(5, dtype=float), np.ones((20, 4), dtype=bool))
    assert np.array_equal(out_zero, np.zeros_like(img)), (
        'All-zero kernel should produce all zeros without NaNs'
    )


def test_convolve_skymodel_constant_image():
    img = np.ones((80, 10), dtype=float)
    msk = np.zeros((80, 10), dtype=bool)
    msk[10:70, :] = True
    fwhm = np.full((80, 10), 2.0, dtype=float)
    fwhm[:, :5] = 3.0

    out = skysub.convolve_skymodel(img, fwhm, msk, subpixel=5, nsample=6)
    assert np.allclose(out[msk], 1.0, atol=1e-10), (
        'convolve_skymodel should preserve a constant image on all unmasked pixels'
    )
