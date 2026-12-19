"""
Unit tests for :mod:`pypeit.core.combine`.
"""
import numpy as np

from pypeit.core import combine


def _reference_sigma_clip(stack, inmask, sigrej, maxiters):
    """
    Simple pixel-by-pixel median/MAD clipping.

    This is used instead of astropy.stats.SigmaClip because the treatment of
    values rejected in earlier iterations depends on the astropy version.
    """
    gpm = inmask.copy()
    for i, j in np.ndindex(stack.shape[1:]):
        for _ in range(maxiters):
            good = gpm[:,i,j].copy()
            if not np.any(good):
                break
            med = np.median(stack[good,i,j])
            std = 1.482602218505602 * np.median(np.abs(stack[good,i,j] - med))
            gpm[:,i,j] &= np.abs(stack[:,i,j] - med) <= sigrej * std
            if np.array_equal(gpm[:,i,j], good):
                break
    return gpm


def test_sigma_clip_axis0_parity():
    rng = np.random.default_rng(404)
    for nimgs, sigrej in [(3, 1.1), (4, 1.3), (5, 1.6), (6, 1.9)]:
        stack = rng.normal(1000.0, 20.0, size=(nimgs, 40, 35))
        stack[0,::5,::7] += 300.0
        inmask = np.ones(stack.shape, dtype=bool)
        inmask[0,3,4] = False
        inmask[1,3,4] = False
        inmask[:,7,8] = False

        expected = _reference_sigma_clip(stack, inmask, sigrej, 5)

        got = combine._sigma_clip_axis0(stack, inmask, sigrej, maxiters=5, chunk=128)
        assert np.array_equal(got, expected), \
            f'Fast sigma-clipping mismatch for nimgs={nimgs}, sigrej={sigrej}'


def test_weighted_combine_and_broadcast_weights():
    rng = np.random.default_rng(505)
    nimgs, nspec, nspat = 5, 30, 25
    sci1 = rng.normal(500.0, 15.0, size=(nimgs, nspec, nspat))
    sci2 = rng.normal(200.0, 10.0, size=(nimgs, nspec, nspat))
    var1 = np.full_like(sci1, 225.0)
    inmask = rng.random(sci1.shape) > 0.05
    inmask[:,0,0] = False

    # 1D, 2D, and 3D weight broadcasting
    w1 = np.array([0.1, 0.2, 0.3, 0.25, 0.15])
    w2 = rng.uniform(0.5, 1.5, size=(nimgs, nspec))
    w3 = rng.uniform(0.5, 1.5, size=(nimgs, nspec, nspat))

    for w in (w1, w2, w3):
        ws = combine.broadcast_weights(w, sci1.shape)
        assert ws.shape == sci1.shape, f'Broadcast weight shape mismatch for ndim={w.ndim}'

        sci_out, var_out, gpm, nused = combine.weighted_combine(
            [sci1, sci2], [var1], inmask, weights=w, sigma_clip=False
        )
        wmask = np.array(ws, dtype=float) * inmask.astype(float)
        wsum = np.sum(wmask, axis=0)
        inv_w = 1.0 / (wsum + (wsum == 0.0))
        expected_s1 = np.sum(sci1 * wmask, axis=0) * inv_w
        expected_s2 = np.sum(sci2 * wmask, axis=0) * inv_w
        expected_v1 = np.sum(var1 * wmask**2, axis=0) * inv_w**2
        assert np.allclose(sci_out[0], expected_s1, rtol=1e-14, atol=1e-13), \
            f'Combined sci1 mismatch for weight ndim={w.ndim}'
        assert np.allclose(sci_out[1], expected_s2, rtol=1e-14, atol=1e-13), \
            f'Combined sci2 mismatch for weight ndim={w.ndim}'
        assert np.allclose(var_out[0], expected_v1, rtol=1e-14, atol=1e-13), \
            f'Combined var1 mismatch for weight ndim={w.ndim}'
        assert np.array_equal(gpm, np.any(inmask, axis=0)), \
            f'Combined gpm mismatch for weight ndim={w.ndim}'
        assert np.array_equal(nused, np.sum(inmask, axis=0)), \
            f'Combined nused mismatch for weight ndim={w.ndim}'

    # Sigma-clipped weighted_combine with outlier
    sci1_cr = sci1.copy()
    sci1_cr[0,10,12] += 5000.0
    sci_clip, _, _, nused_clip = combine.weighted_combine(
        [sci1_cr], [var1], np.ones_like(inmask), weights=w1,
        sigma_clip=True, sigma_clip_stack=sci1_cr
    )
    assert nused_clip[10,12] < nimgs, 'Outlier pixel should be clipped by weighted_combine'
    assert abs(sci_clip[0][10,12] - 500.0) < 100.0, \
        'Clipped combined value should reject the injected outlier'
