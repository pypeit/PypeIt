"""
Module to run tests on scattered-light modeling and fine correction.
"""

import numpy as np
from scipy import interpolate, ndimage, signal

from pypeit.core import scattlight


def _reference_scattered_light_model(param, img):
    """Reference implementation using meshgrid and RectBivariateSpline."""
    sigmx_g, sigmy_g, sigmx_l, sigmy_l = param[0], param[1], param[2], param[3]
    shft_spec, shft_spat, zoom_spec, zoom_spat = param[4], param[5], param[6], param[7]
    constant, kern_angle, kern_scale = param[8], param[9], param[10]
    polyterms_spat = param[11:13]
    polyterms_spec = param[13:]

    specvec, spatvec = np.arange(img.shape[0]), np.arange(img.shape[1])
    spat, spec = np.meshgrid(spatvec / (spatvec.size - 1), specvec / (specvec.size - 1))
    polyscale = spat * (polyterms_spat[0] + polyterms_spat[1] * spec)
    for pp in range(polyterms_spec.size):
        polyscale += polyterms_spec[pp] * spec ** pp

    sigmx, sigmy = max(sigmx_g, sigmx_l), max(sigmy_g, sigmy_l)
    xkern, ykern = np.meshgrid(
        np.arange(int(10 * sigmx)) - 5 * sigmx,
        np.arange(int(10 * sigmy)) - 5 * sigmy
    )
    xkernrot = xkern * np.cos(kern_angle) - ykern * np.sin(kern_angle)
    ykernrot = xkern * np.sin(kern_angle) + ykern * np.cos(kern_angle)
    kernel_gaussian = np.exp(-((xkernrot / sigmx_g) ** 2 + (ykernrot / sigmy_g) ** 2))
    kernel_gaussian /= np.sum(kernel_gaussian)
    kernel_lorentzian = 1.0 / ((xkernrot / sigmx_l) ** 2 + (ykernrot / sigmy_l) ** 2 + 1.0)
    kernel_lorentzian /= np.sum(kernel_lorentzian)
    kernel = kernel_lorentzian + kern_scale * kernel_gaussian
    kernel /= np.sum(kernel)

    scale_img = polyscale * signal.oaconvolve(img, kernel, mode='same')
    spl = interpolate.RectBivariateSpline(specvec, spatvec, scale_img, kx=1, ky=1)
    return constant + spl(
        zoom_spec * (specvec + shft_spec), zoom_spat * (spatvec + shft_spat)
    )


def test_scattered_light_model_and_resid_parity():
    rng = np.random.default_rng(101)
    img = rng.uniform(5.0, 500.0, size=(80, 90))
    # Include shifts and zoom values that sample outside both low and high edges
    param = np.array([
        3.5, 2.8, 4.0, 3.2,
        -2.4, 3.1, 1.04, 0.97,
        2.5, 0.25, 0.7,
        0.03, -0.02,
        0.06, 0.015, -0.008
    ])
    expected = _reference_scattered_light_model(param, img)
    actual = scattlight.scattered_light_model(param, img)
    assert np.allclose(actual, expected, rtol=1e-12, atol=1e-12), \
        'scattered_light_model should match RectBivariateSpline reference'

    mask = np.zeros(img.shape, dtype=bool)
    mask[5:75:3, 4:86:4] = True
    wpix = np.where(mask)
    expected_resid = img[wpix] - expected[wpix]
    actual_resid = scattlight.scattlight_resid(param, wpix, img)
    assert np.allclose(actual_resid, expected_resid, rtol=1e-12, atol=1e-12), \
        'scattlight_resid should match full-model residual at wpix'


def test_scattered_light_evaluator_caching(monkeypatch):
    rng = np.random.default_rng(102)
    img = rng.uniform(10.0, 200.0, size=(60, 64))
    wpix = np.where(rng.random(img.shape) < 0.1)
    param = np.array([
        2.5, 2.0, 3.0, 2.5,
        1.2, -1.5, 1.01, 0.99,
        1.0, 0.1, 0.5,
        0.02, -0.01,
        0.04, 0.01, 0.002
    ])

    call_count = {'n': 0}
    orig_oaconvolve = signal.oaconvolve

    def counted_oaconvolve(*args, **kwargs):
        call_count['n'] += 1
        return orig_oaconvolve(*args, **kwargs)

    monkeypatch.setattr(signal, 'oaconvolve', counted_oaconvolve)

    evaluator = scattlight._ScattLightResidEvaluator(wpix, img)
    r0 = evaluator(param)
    assert call_count['n'] == 1, 'First evaluation should run oaconvolve once'

    # Perturb a non-kernel parameter (shift/zoom/poly/constant) -> cache hit
    param_shift = param.copy()
    param_shift[4] += 0.25
    param_shift[13] += 0.005
    r1 = evaluator(param_shift)
    assert call_count['n'] == 1, \
        'Perturbing non-kernel parameters should reuse cached oaconvolve result'
    expected_r1 = scattlight.scattlight_resid(param_shift, wpix, img)
    assert np.allclose(r1, expected_r1, rtol=1e-12, atol=1e-12), \
        'Cached residual evaluation should match uncached scattlight_resid'

    # Perturb a kernel parameter -> cache miss
    param_kern = param_shift.copy()
    param_kern[0] += 0.2
    r2 = evaluator(param_kern)
    assert call_count['n'] == 3, \
        'Perturbing a kernel parameter should trigger a new oaconvolve call'
    expected_r2 = _reference_scattered_light_model(param_kern, img)
    assert np.allclose(r2, img[wpix] - expected_r2[wpix], rtol=1e-12, atol=1e-12), \
        'Kernel-updated residual should match reference scattered_light_model'


def test_fine_correction_poly_parity():
    rng = np.random.default_rng(103)
    nspec, nspat = 80, 120
    frame = rng.normal(12.0, 3.0, size=(nspec, nspat))
    bpm = rng.random((nspec, nspat)) < 0.02
    offslit = np.zeros((nspec, nspat), dtype=bool)
    for c0 in range(0, nspat, 20):
        offslit[:, c0:c0 + 4] = True
    # Force one under-determined row (2 good pixels for polyord=2) to exercise
    # the np.polyfit fallback path alongside the batched solver
    offslit[17, :] = False
    offslit[17, [10, 80]] = True
    bpm[17, [10, 80]] = False

    polyord = 2
    actual = scattlight.fine_correction(frame, bpm, offslit, method='poly', polyord=polyord)

    gpm = np.logical_not(bpm)
    xspat = np.linspace(0, 1, nspat)
    ref_model = np.zeros_like(frame)
    for yy in range(nspec):
        gd = np.where(offslit[yy, :] & gpm[yy, :])
        coeff = np.polyfit(xspat[gd], frame[yy, :][gd], polyord)
        ref_model[yy, :] = np.polyval(coeff, xspat)
    expected = ndimage.gaussian_filter(ndimage.median_filter(ref_model, size=(50, 1)), sigma=10)

    assert np.allclose(actual, expected, rtol=1e-11, atol=1e-11), \
        'Vectorized fine_correction(method="poly") should match row-by-row polyfit'
