import pytest

import numpy as np

from scipy.special import erf

from pypeit.core import moment

def test_basics():
    c = [45,50,55]
    img = np.zeros((len(c),100), dtype=float)
    x = np.arange(100)
    sig = 5.
    for i,_c in enumerate(c):
        img[i,:] = (erf((x-c[i]+0.5)/np.sqrt(2)/sig) 
                    - erf((x-c[i]-0.5)/np.sqrt(2)/sig))/2.

    # Calculate all moments at one column and row
    mu, mue, flag = moment.moment1d(img, 50, 40., row=0, order=[0,1,2])
    assert np.allclose(mu, np.array([0.99858297, 45.02314924,  4.97367636]))
    
    # Calculate all moments at one column for all rows
    assert np.allclose(moment.moment1d(img, 50, 40., order=[0,1,2])[0],
                       np.array([[ 0.99858297,  0.99993125,  0.99858297],
                                 [45.02314924, 50.        , 54.97685076],
                                 [ 4.97367636,  5.00545947,  4.97367636]]))
    
    # Calculate zeroth moments in all rows centered at column 50
    assert np.allclose(moment.moment1d(img, 50, 40., order=0)[0],
                       np.array([0.99858297, 0.99993125, 0.99858297]))

    # Calculate zeroth moments in all rows for three column positions
    assert np.allclose(moment.moment1d(img, [45,50,55], 40., order=0, mesh=True)[0],
                       np.array([[0.99993125, 0.99858297, 0.97670951],
                                 [0.99858297, 0.99993125, 0.99858297],
                                 [0.97670951, 0.99858297, 0.99993125]]))

    # Calculate zeroth moments in each row with one column center per row
    assert np.allclose(moment.moment1d(img, [45,50,55], 40., row=[0,1,2], order=0)[0],
                       np.array([0.99993125, 0.99993125, 0.99993125]))

    # Calculate the first moment in a column for all rows
    assert np.allclose(moment.moment1d(img, 50, 40., row=[0,1,2], order=1)[0],
                       np.array([45.02314924, 50.        , 54.97685076]))

    # Or pick a column unique to each row
    assert np.allclose(moment.moment1d(img, [43,52,57], 40., row=[0,1,2], order=1)[0],
                       np.array([44.99688181, 50.00311819, 55.00311819]))


def test_bounded():
    c = [45,50,55]
    img = np.zeros((len(c),100), dtype=float)
    x = np.arange(100)
    sig = 5.
    for i,_c in enumerate(c):
        img[i,:] = (erf((x-c[i]+0.5)/np.sqrt(2)/sig) 
                    - erf((x-c[i]-0.5)/np.sqrt(2)/sig))/2.

    # Should find first moment is less than 49, meaning that the moment
    # is set to the input and flagged
    mu, mue, flag = moment.moment1d(img, 50, 40., row=0, order=[0,1,2],
                                    bounds=([0.9,-1.,4],[1.1,1.,6]))
    assert mu[1] == 50. and flag[1]


def test_center_uniform():
    """
    Test the centering algorithm with uniform weighting
    """

    ngau = 10
    npix = 200

    # Make a Gaussian comb with some random subpixel offsets
    xi = np.arange(ngau,npix,npix//ngau, dtype=float)
    xt = xi + np.round(np.random.normal(scale=1., size=xi.size), decimals=1)
    img = np.zeros((1,npix), dtype=float)
    x = np.arange(npix) 
    for c in xt:
        img[0,:] += (erf((x-c+0.5)/np.sqrt(2)/2) - erf((x-c-0.5)/np.sqrt(2)/2))/2.

    xr, xe, bad = moment.moment1d(img, xi, 10., row=0, order=1)

    assert np.mean(np.absolute(xi-xt)) - np.mean(np.absolute(xr-xt)) > 0, \
                'Recentering did not improve the mean difference'
    assert np.std(xi-xt) - np.std(xr-xt) > 0, \
                'Recentering did not improve the standard deviation in the difference'

def test_center_gaussian():
    """
    Test the centering algorithm with Gaussian weighting
    """
    ngau = 10
    npix = 200

    # Make a Gaussian comb with some random subpixel offsets
    xi = np.arange(ngau,npix,npix//ngau, dtype=float)
    xt = xi + np.round(np.random.normal(scale=1., size=xi.size), decimals=1)
    img = np.zeros((1,npix), dtype=float)
    x = np.arange(npix) 
    for c in xt:
        img[0,:] += (erf((x-c+0.5)/np.sqrt(2)/2) - erf((x-c-0.5)/np.sqrt(2)/2))/2.

    xr, xe, bad = moment.moment1d(img, xi, 4., row=0, weighting='gaussian', order=1)

    assert np.mean(np.absolute(xi-xt)) - np.mean(np.absolute(xr-xt)) > 0, \
                'Recentering did not improve the mean difference'
    assert np.std(xi-xt) - np.std(xr-xt) > 0, \
                'Recentering did not improve the standard deviation in the difference'

def test_extract():
    """
    Test a simple zeroth moment flux extraction
    """
    ngau = 10
    npix = 2000
    sig = 10.
    delt = sig

    # Make a Gaussian comb with some random subpixel offsets
    xi = np.arange(npix//ngau//2,npix,npix//ngau, dtype=float)
    xt = xi + np.round(np.random.normal(scale=1., size=xi.size), decimals=1)
    img = np.zeros((1,npix), dtype=float)
    x = np.arange(npix) 
    for c in xt:
        img[0,:] += (erf((x-c+0.5)/np.sqrt(2)/sig) - erf((x-c-0.5)/np.sqrt(2)/sig))/2.

    xr, xe, bad = moment.moment1d(img, xt, delt*2, row=0, order=0)

    truth = (erf(delt/np.sqrt(2)/sig) - erf(-delt/np.sqrt(2)/sig))/2.
    assert np.mean(np.absolute(xr-truth)) < 1e-3, 'Extraction inaccurate'


def test_width():
    """
    Test the measurement of the second moment
    """
    ngau = 10
    npix = 2000
    sig = 10.
    delt = 3*sig

    # Make a Gaussian comb with some random subpixel offsets
    xi = np.arange(npix//ngau//2,npix,npix//ngau, dtype=float)
    xt = xi + np.round(np.random.normal(scale=1., size=xi.size), decimals=1)
    img = np.zeros((1,npix), dtype=float)
    x = np.arange(npix) 
    for c in xt:
#        img[0,:] += np.exp(-np.square((x-c)/sig)/2)
        img[0,:] += (erf((x-c+0.5)/np.sqrt(2)/sig) - erf((x-c-0.5)/np.sqrt(2)/sig))/2.

    xr, xe, bad = moment.moment1d(img, xt, delt*2, row=0, order=2)

    assert np.absolute(np.mean(xr/sig)-1) < 0.02, 'Second moment should be good to better than 2%'




def test_mixed_widths():
    """
    Apertures of different widths in one call match separate scalar-width calls
    """
    rng = np.random.default_rng(2222)
    img = rng.normal(size=(20, 200)) + 10.
    col = np.column_stack([np.full(20, 30.3), np.full(20, 90.7), np.full(20, 150.5)])
    col += rng.uniform(-1., 1., size=col.shape)
    width = np.array([4.2, 12.6, 7.0])
    _width = np.broadcast_to(width, col.shape)

    mixed = moment.moment1d(img, col, _width)[0]
    for i, w in enumerate(width):
        single = moment.moment1d(img, col[:,i], w)[0]
        assert np.allclose(mixed[:,i], single, rtol=0, atol=1e-12), \
            f'Aperture {i} with width {w} truncated in mixed-width call'


def test_mixed_widths_subpixel_nan_outside_aperture():
    """
    Widths that differ but span one pixel keep the original window, so a
    non-finite pixel just past the aperture does not reach its result
    """
    img = np.full((1, 100), 10.)
    # Aperture 0 spans pixels 10-11 and aperture 1 is only pixel 50
    col = np.array([[10.5, 50.0]])
    width = np.array([[0.9, 0.8]])
    expected = moment.moment1d(img, col, width)[0]
    # This pixel is two beyond the start of aperture 0
    img[0,12] = np.nan
    result = moment.moment1d(img, col, width)[0]
    assert np.array_equal(result, expected), 'NaN outside the aperture changed the result'


def test_mixed_widths_nan_beyond_narrow_aperture():
    """
    A non-finite pixel in the padding added for a wider aperture does not
    reach a narrower one
    """
    img = np.full((1, 100), 10.)
    col = np.array([[20.0, 60.0]])
    width = np.array([[2.0, 12.0]])
    expected = moment.moment1d(img, col, width)[0]
    # In the window of the first aperture only because of the second's width
    img[0,26] = np.nan
    result = moment.moment1d(img, col, width)[0]
    assert np.array_equal(result, expected), 'NaN in the padding changed the narrow aperture'


def test_moment1d_chunked_and_edge_cases():
    rng = np.random.default_rng(55)
    nrow, ncol = 450, 80
    img = rng.uniform(5.0, 20.0, size=(nrow, ncol))
    ivar = rng.uniform(0.1, 2.0, size=(nrow, ncol))
    ivar[10,:] = 0.0
    bpm = np.zeros((nrow, ncol), dtype=bool)
    bpm[20,15] = True
    fwgt = rng.uniform(0.5, 1.5, size=(nrow, ncol))

    # 450 * 40 = 18000 apertures > 16384 chunk size, testing multi-chunk assembly
    cols = np.linspace(5.0, 74.0, 40)
    for weighting in ('uniform', 'gaussian'):
        mu, mue, mum = moment.moment1d(
            img, cols, 3.5, ivar=ivar, bpm=bpm, fwgt=fwgt, weighting=weighting,
            order=[0, 1, 2], fill_error=-9.0
        )
        assert mu.shape == (3, nrow, 40), f'Unexpected mu shape for {weighting} weighting'
        # Row 10 has all-zero ivar -> all moment errors must equal fill_error
        assert np.all(mue[:,10,:] == -9.0), \
            f'All-zero ivar row should yield fill_error for {weighting} weighting'
        # Order-1-only path (skips _var0) must match the order-1 slice of [0, 1, 2]
        mu1, mue1, mum1 = moment.moment1d(
            img, cols, 3.5, ivar=ivar, bpm=bpm, fwgt=fwgt, weighting=weighting,
            order=1, fill_error=-9.0
        )
        assert np.array_equal(mu1, mu[1]), f'Order-1 mu mismatch for {weighting} weighting'
        assert np.array_equal(mue1, mue[1]), f'Order-1 mue mismatch for {weighting} weighting'
        assert np.array_equal(mum1, mum[1]), f'Order-1 mum mismatch for {weighting} weighting'

