"""
Tests for the telluric model fitting routines in :mod:`pypeit.core.telluric`.
"""

import numpy as np
import scipy.optimize
import scipy.special

from pypeit.core import telluric


def mock_tell_dict(npca=3, seed=42):
    """
    Construct a small, synthetic PCA telluric model with the same structure as
    the dictionary returned by :func:`pypeit.core.telluric.read_telluric_pca`.
    The model has a set of Gaussian absorption lines; each PCA component
    varies the depths of a random subset of the lines.
    """
    rng = np.random.default_rng(seed)
    dloglam = 2e-6
    loglam = np.log10(7000.) + dloglam*np.arange(6000)
    wave = 10**loglam
    nlines = 60
    centers = rng.uniform(wave[300], wave[-300], nlines)
    widths = rng.uniform(0.03, 0.06, nlines)
    profiles = np.exp(-0.5*((wave[None,:] - centers[:,None])/widths[:,None])**2)
    depths = rng.uniform(0.1, 1.5, nlines)
    components = [np.arcsinh(depths @ profiles)]
    for _ in range(npca):
        subset = rng.random(nlines) < 0.3
        components.append(0.2*np.arcsinh((depths*subset) @ profiles))
    bounds = np.array([[1.] + [-1.]*npca, [1.] + [1.]*npca])
    return dict(
        wave_grid=wave, dloglam=dloglam, tell_pad_pix=40, ncomp_tell_pca=npca,
        tell_pca=np.array(components), bounds_tell_pca=bounds, teltype='pca'
    )


def mock_fit_problem(theta_tell_true, npca=3, resln_guess=40000., seed=1):
    """
    Construct synthetic data and the ``arg_dict`` needed by
    :func:`pypeit.core.telluric.tellfit` for a telluric model multiplied by an
    exponentiated Legendre polynomial object model.
    """
    tell_dict = mock_tell_dict(npca=npca)
    ind_lower, ind_upper = 500, 5500
    wave = tell_dict['wave_grid'][ind_lower:ind_upper+1]
    obj_dict = dict(
        wave=wave, wave_min=wave.min(), wave_max=wave.max(), func='legendre', model='exp'
    )
    theta_obj_true = np.array([np.log(1000.), 0.05, -0.02])
    obj_model, _ = telluric.eval_poly_model(theta_obj_true, obj_dict)
    tell_model = telluric.eval_telluric(
        theta_tell_true, tell_dict, ind_lower=ind_lower, ind_upper=ind_upper
    )
    rng = np.random.default_rng(seed)
    sigma = 10.
    flux = obj_model*tell_model + sigma*rng.standard_normal(wave.size)
    ivar = np.full(wave.size, 1/sigma**2)
    gpm = np.ones(wave.size, dtype=bool)

    obj_dict['obj_theta_guess'] = theta_obj_true + np.array([0.02, -0.01, 0.01])
    bounds_obj = [(c - 1., c + 1.) for c in theta_obj_true]
    bounds_tell = [(-1., 1.)]*npca \
                    + [(0.6*resln_guess, 1.4*resln_guess), (-5., 5.), (0.999, 1.001)]
    tell_guess = np.concatenate([np.zeros(npca), [resln_guess, 0., 1.]])
    arg_dict = dict(
        ivar=ivar, tell_dict=tell_dict, ind_lower=ind_lower, ind_upper=ind_upper,
        tell_npca=npca, obj_model_func=telluric.eval_poly_model, obj_dict=obj_dict,
        bounds=bounds_obj + bounds_tell, rng=np.random.default_rng(777), ballsize=5e-4,
        popsize=5, tol=1e-3, recombination=0.7, diff_evol_maxiter=20, polish=False,
        disp=False, debug=False, optimizer='least_squares', tell_guess=tell_guess
    )
    theta_true = np.concatenate([theta_obj_true, theta_tell_true])
    return flux, gpm, arg_dict, theta_true


def test_shift_telluric():
    rng = np.random.default_rng(3)
    nspec = 501
    dloglam = 1e-5
    loglam = np.log10(7000.) + dloglam*np.arange(nspec)
    model = rng.random(nspec)

    shifted = telluric.shift_telluric(model, loglam, dloglam, 0., 1.)
    assert np.allclose(shifted, model), 'No shift and no stretch should return the input'

    shifted = telluric.shift_telluric(model, loglam, dloglam, 2., 1.)
    assert np.allclose(shifted[:-2], model[2:]), \
        'A shift of 2 pixels should move the model by 2 pixels'

    shifted = telluric.shift_telluric(model, loglam, dloglam, 0., 1.0005)
    assert np.isclose(shifted[nspec//2], model[nspec//2]), \
        'The stretch should be applied about the central pixel'
    assert not np.isclose(shifted[10], model[10]), \
        'The stretch should change the model away from the central pixel'


def test_eval_telluric_range():
    tell_dict = mock_tell_dict()
    theta_tell = np.array([0.1, -0.2, 0.3, 40000., 0.5, 1.])
    full = telluric.eval_telluric(theta_tell, tell_dict)
    assert full.size == tell_dict['wave_grid'].size, \
        'Default index range should return the model over the full wavelength grid'
    sub = telluric.eval_telluric(theta_tell, tell_dict, ind_lower=500, ind_upper=5500)
    assert sub.size == 5001, 'Output should cover ind_lower to ind_upper, inclusive'
    assert np.all((sub > 0) & (sub <= 1)), 'Telluric transmission should be in (0,1]'


def test_qso_pca_eval_shift():
    rng = np.random.default_rng(5)
    nspec = 1000
    dloglam = 1e-4
    loglam = np.log10(7000.) + dloglam*np.arange(nspec)
    components = 0.1*rng.standard_normal((3, nspec))
    pca_dict = dict(npca=3, components=components, z_fid=3., dloglam=dloglam)
    theta = np.array([3., 2., 0.3, -0.1])
    unshifted = telluric.qso_pca_eval(theta, pca_dict)

    # Redshift giving an integer shift of 5 pixels
    theta_shift = theta.copy()
    theta_shift[0] = 4.*10**(5*dloglam) - 1.
    shifted = telluric.qso_pca_eval(theta_shift, pca_dict)
    assert np.allclose(shifted[5:], unshifted[:-5]), \
        'An integer-pixel redshift offset should shift the model by that many pixels'
    assert np.allclose(shifted[:5], unshifted[0]), \
        'Pixels shifted in from beyond the array should take the end value, not wrap around'

    # A half-pixel shift should be the average of the two neighboring pixels
    theta_shift[0] = 4.*10**(0.5*dloglam) - 1.
    shifted = telluric.qso_pca_eval(theta_shift, pca_dict)
    assert np.allclose(shifted[1:], 0.5*(unshifted[1:] + unshifted[:-1])), \
        'A sub-pixel redshift offset should interpolate the model'


def test_tellfit_resid():
    theta_tell_true = np.array([0.3, -0.2, 0.1, 44000., 1.7, 1.])
    flux, gpm, arg_dict, theta_true = mock_fit_problem(theta_tell_true)
    gpm[::7] = False
    resid = telluric.tellfit_resid(theta_true, flux, gpm, arg_dict)
    assert np.all(resid[np.logical_not(gpm)] == 0), 'Masked pixels should have zero residual'
    assert np.isclose(
        np.sum(scipy.special.huber(2., resid)),
        telluric.tellfit_chi2(theta_true, flux, gpm, arg_dict)
    ), 'The Huber loss of the residuals should equal the loss from tellfit_chi2'


def test_tellfit_least_squares():
    theta_tell_true = np.array([0.3, -0.2, 0.1, 44000., 1.7, 1.])
    flux, gpm, arg_dict, theta_true = mock_fit_problem(theta_tell_true)
    result, model, ivartot = telluric.tellfit(flux, gpm, arg_dict)
    loss_true = telluric.tellfit_chi2(theta_true, flux, gpm, arg_dict)
    assert result.success, 'The least-squares fit should converge'
    assert result.fun <= loss_true, 'The best-fit loss should not exceed the loss at the truth'
    assert np.isclose(result.x[-2], theta_tell_true[-2], atol=0.1), \
        'The fit should recover the shift'
    assert np.isclose(result.x[-3], theta_tell_true[-3], rtol=0.03), \
        'The fit should recover the resolution'
    assert model.shape == flux.shape and ivartot.shape == flux.shape, \
        'The model and inverse variance should have the shape of the data'

    # A refit initialized from the previous result should give the same answer
    refit, _, _ = telluric.tellfit(flux, gpm, arg_dict, init_from_last=result)
    assert np.isclose(refit.fun, result.fun, rtol=1e-6), \
        'Refitting from the previous solution should not change the loss'


def test_tellfit_diff_evol_init(monkeypatch):
    theta_tell_true = np.array([0.3, -0.2, 0.1, 44000., 1.7, 1.])
    flux, gpm, arg_dict, theta_true = mock_fit_problem(theta_tell_true)
    arg_dict['optimizer'] = 'diff_evol'
    arg_dict['obj_dict']['init_obj_opt_theta'] = theta_true[:3]

    # Capture the arguments passed to differential_evolution instead of running it
    captured = {}
    def mock_differential_evolution(func, bounds, **kwargs):
        captured.update(kwargs)
        return scipy.optimize.OptimizeResult(x=theta_true, fun=0., success=True, nit=0)
    monkeypatch.setattr(scipy.optimize, 'differential_evolution', mock_differential_evolution)

    telluric.tellfit(flux, gpm, arg_dict)
    assert captured['tol'] == arg_dict['tol'], 'The tolerance should be passed to the optimizer'
    init = captured['init']
    nsamples = arg_dict['popsize']*len(arg_dict['bounds'])
    assert init.shape == (nsamples, len(arg_dict['bounds'])), \
        'The initial population should have popsize*nparams members'
    for i, (lower, upper) in enumerate(arg_dict['bounds']):
        assert np.all((init[:,i] >= lower) & (init[:,i] <= upper)), \
            f'Initial population for parameter {i} should be within its bounds'
    for i, (lower, upper) in enumerate(arg_dict['bounds'][3:], start=3):
        assert np.ptp(init[:,i]) > 0.5*(upper - lower), \
            f'Latin hypercube for telluric parameter {i} should span its bounds'
