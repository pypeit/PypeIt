from IPython import embed
import numpy as np
from scipy import ndimage

from pypeit.core.fitting import robust_fit
from pypeit.core import trace

# Left and right edges uses for testing
# Pulled from keck_hires_hs1700+6416_h45ah_red_b2_ech_0.00_xd_-0.00_1x2
def ex_lefts():
    return np.array([ 387.48466467,  419.74944269,  452.7626946 ,  486.59039802,
                      521.24024038,  556.68944113,  592.94414902,  630.05184547,
                      668.02586614,  706.90703733,  746.73026992,  787.53311534,
                      829.35374693,  872.23568857,  916.22050729,  961.34921725,
                     1007.74046978, 1105.14334103, 1155.39584898, 1207.07871502,
                     1260.25865643, 1315.01036114, 1371.41261315, 1429.54436242,
                     1489.49852871, 1551.36901195, 1615.26125598, 1681.28568972,
                     1749.55792592, 1820.21637138, 1893.40015359, 1969.26214779,
                     2048.00900207, 2130.08866216, 2215.01472161, 2303.39330558,
                     2395.47431655, 2491.51937196, 2591.80187799, 2696.6263941 ,
                     2806.40894244, 2921.55324348])

def ex_rights():
    return np.array([ 417.3750106 ,  450.0306145 ,  483.27774126,  517.18974649,
                      551.84420416,  587.25718106,  623.53074822,  660.61932348,
                      698.58047385,  737.44928937,  777.25633863,  818.0477269 ,
                      859.85375605,  902.71292489,  946.67158948,  991.79414868,
                     1038.49793985, 1135.55065652, 1185.77954643, 1237.44393944,
                     1290.60859833, 1345.34978922, 1401.7396414 , 1459.86011192,
                     1519.8027442 , 1581.66637517, 1645.55134019, 1711.58372343,
                     1779.84232834, 1850.50167339, 1923.68888709, 1999.56313505,
                     2078.21066646, 2160.49703097, 2245.45457385, 2333.85552002,
                     2425.93486802, 2521.95453935, 2622.25346894, 2727.15466796,
                     2837.05077696, 2952.32806799])

def test_find_missing_orders():
    left = ex_lefts()
    right = ex_rights()

    gap = left[1:] - right[:-1]
    width = right - left
    cen = (right + left)/2

    width_fit = robust_fit(cen, width, 3, function='legendre',
                           lower=3., upper=3., maxiter=5, sticky=True)
    gap_fit = robust_fit(cen[:-1], gap, 3, function='legendre',
                         lower=3., upper=3., maxiter=5, sticky=True)

    order_cen, order_missing = trace.find_missing_orders(cen, width_fit, gap_fit)

    assert order_cen.size > cen.size, 'Should be missing orders'
    assert np.sum(order_missing) == 1, 'Should find 1 missing order'
    assert np.where(order_missing)[0][0] == 17, 'Missing order incorrect'


def test_extrapolate_orders():
    left = ex_lefts()
    right = ex_rights()

    gap = left[1:] - right[:-1]
    width = right - left
    cen = (right + left)/2

    width_fit = robust_fit(cen, width, 3, function='legendre',
                           lower=3., upper=3., maxiter=5, sticky=True)
    gap_fit = robust_fit(cen[:-1], gap, 3, function='legendre',
                         lower=3., upper=3., maxiter=5, sticky=True)

    min_spat = 200.
    max_spat = 3100.
    lower_order_cen, upper_order_cen \
            = trace.extrapolate_orders(cen, width_fit, gap_fit, min_spat, max_spat)
    
    assert lower_order_cen.size == 6, 'Incorrect number of lower extrapolations'
    assert upper_order_cen.size == 1, 'Incorrect number of upper extrapolations'
    assert np.all(lower_order_cen > min_spat), 'Extrapolations outside specified range'
    assert np.all(upper_order_cen < max_spat), 'Extrapolations outside specified range'


def _ref_identify_traces(edge_img, max_spatial_separation=4, follow_span=10,
                         minimum_spec_length=50):
    lx, ly = np.where(edge_img == -1)
    rx, ry = np.where(edge_img == 1)
    x = np.concatenate((lx, rx))
    y = np.concatenate((-ly, ry))
    traceid = np.full_like(x, -1)
    last = 0
    for row in range(np.amin(x), np.amax(x) + 1):
        indx = x == row
        in_row = np.sum(indx)
        if in_row == 0:
            continue
        prev_indx = np.logical_and(x < row, x > row - follow_span)
        if not np.any(prev_indx):
            traceid[indx] = np.arange(in_row) + last
            last += in_row
            continue
        uniq_y, uniq_i = np.unique(y[prev_indx], return_index=True)
        uniq_t = traceid[prev_indx][uniq_i]
        row_trace = np.full(in_row, -1)
        for i, _y in enumerate(y[indx]):
            dist = np.absolute(uniq_y - _y)
            mindist = np.argmin(dist)
            if dist[mindist] < max_spatial_separation:
                row_trace[i] = uniq_t[mindist]
        unassigned = row_trace == -1
        n_unassigned = np.sum(unassigned)
        row_trace[unassigned] = np.arange(n_unassigned) + last
        last += n_unassigned
        traceid[indx] = row_trace
    indx = y < 0
    left, reconstruct, counts = np.unique(traceid[indx], return_inverse=True, return_counts=True)
    good_trace = counts > minimum_spec_length
    left[:] = 0
    left[good_trace] = -1 - np.arange(np.sum(good_trace))
    traceid[indx] = left[reconstruct]
    indx = np.logical_not(indx)
    right, reconstruct, counts = np.unique(traceid[indx], return_inverse=True, return_counts=True)
    good_trace = counts > minimum_spec_length
    right[:] = 0
    right[good_trace] = 1 + np.arange(np.sum(good_trace))
    traceid[indx] = right[reconstruct]
    traceid_img = np.zeros_like(edge_img, dtype=int)
    traceid_img[x,np.absolute(y)] = traceid
    return traceid_img


def test_identify_traces_matches_reference():
    nspec, nspat = 160, 100
    edge_img = np.zeros((nspec, nspat), dtype=int)
    rows = np.arange(nspec)
    # Multiple curving traces with gaps, a short spurious fragment, and a col-0 left edge
    for l0, r0 in [(0, 12), (25, 42), (55, 78)]:
        lcols = np.clip(np.rint(l0 + 0.03 * rows).astype(int), 0, nspat - 1)
        rcols = np.clip(np.rint(r0 + 0.03 * rows).astype(int), 0, nspat - 1)
        keep = (rows < 70) | (rows > 74)  # 5-row gap within follow_span=10
        edge_img[rows[keep],lcols[keep]] = -1
        edge_img[rows[keep],rcols[keep]] = 1
    # Short trace that should be rejected by minimum_spec_length
    edge_img[20:40,90] = -1
    edge_img[20:40,95] = 1

    ref = _ref_identify_traces(
        edge_img, max_spatial_separation=4, follow_span=10, minimum_spec_length=50
    )
    got = trace.identify_traces(
        edge_img, max_spatial_separation=4, follow_span=10, minimum_spec_length=50
    )
    assert np.array_equal(got, ref), (
        'Optimized identify_traces should match the reference implementation bit-for-bit'
    )


def test_detect_slit_edges_grow_bpm_odd_and_even():
    rng = np.random.default_rng(17)
    nspec, nspat = 40, 80
    flux = np.full((nspec, nspat), 100.0)
    flux[:,20:60] = 5000.0
    bpm = rng.random((nspec, nspat)) < 0.05
    bpm[:,0] = True
    bpm[10,-1] = True

    for grow_bpm in [1, 2, 3, 4, 5, 6]:
        sobel_got, edge_got = trace.detect_slit_edges(flux, bpm=bpm, grow_bpm=grow_bpm)
        sobel_unmasked, edge_unmasked = trace.detect_slit_edges(flux, bpm=bpm, grow_bpm=0)
        kernel = np.ones((1, grow_bpm)) / float(grow_bpm)
        ref_grow = ndimage.convolve(bpm.astype(float), kernel, mode='nearest') > 0.0
        assert np.array_equal(sobel_got, sobel_unmasked * (1 - ref_grow)), (
            f'sobel_sig bpm growth mismatch for grow_bpm={grow_bpm}'
        )
        assert np.array_equal(edge_got, edge_unmasked * (1 - ref_grow)), (
            f'edge_img bpm growth mismatch for grow_bpm={grow_bpm}'
        )



