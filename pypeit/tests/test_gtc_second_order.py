"""
Tests of the treatment of second-order light in GTC/OSIRIS+ and GTC/MAAT data.
"""
from astropy.io import fits
import numpy as np
import pytest

from pypeit.core import datacube
from pypeit.spectrographs.util import load_spectrograph

GTC = ['gtc_osiris_plus', 'gtc_maat']
# The wavelengths above which there is second-order light
ONSET = {'R300B': 6500.0, 'R1000B': 6300.0}


def _standard_star(dispname, slope, wave_min=3000.0):
    """
    Simulate the spectrum of a standard star with second-order light.

    Parameters
    ----------
    dispname : str
        Name of the grism.
    slope : float
        Power-law slope of the spectrum.  Negative for a blue star.
    wave_min : float, optional
        Minimum wavelength of the spectrum.

    Returns
    -------
    wave, counts, ivar : `numpy.ndarray`_
        The wavelengths, total counts, and inverse variance.
    first : `numpy.ndarray`_
        The counts without the second-order light.
    """
    # The pixels do not all have the same width
    wave = np.arange(wave_min, 9780.0, 2.5)
    wave = wave + 2e-6 * (wave - 6000.0)**2
    dwave = np.gradient(wave)
    throughput = np.exp(-0.5 * ((wave - 5500.0) / 1500.0)**2)
    first = 1e4 * (wave / 5500.0)**slope * throughput * dwave
    # The first-order counts per Angstrom, also outside the observed range
    wave2, ratio = load_spectrograph('gtc_maat').second_order_ratio(dispname, wave)
    second = ratio * 1e4 * (wave2 / 5500.0)**slope \
        * np.exp(-0.5 * ((wave2 - 5500.0) / 1500.0)**2) * dwave
    second[wave < ONSET[dispname]] = 0.0
    counts = first + second
    return wave, counts, 1 / counts, first


@pytest.mark.parametrize('name', GTC)
def test_second_order_ratio(name):
    """The second-order images of the Hg lines in the arc frames, and the ratio
    of their counts to those in first order, must be recovered.
    """
    spectrograph = load_spectrograph(name)
    for dispname, wave1, wave2, ratio in [
        ('R300B', 7106.9, 3650.9, 0.984), ('R300B', 7933.8, 4047.3, 0.294),
        ('R300B', 8577.4, 4359.3, 0.123), ('R1000B', 6897.1, 3651.2, 1.52),
        ('R1000B', 7774.8, 4047.7, 0.492)
    ]:
        _wave2, _ratio = spectrograph.second_order_ratio(dispname, np.array([wave1]))
        assert abs(_wave2[0] - wave2) < 1.0, \
            f'{dispname}: {wave2} Angstrom should be at {wave1} Angstrom in second order, ' \
            f'not {_wave2[0]}'
        # Counts per Angstrom of first-order wavelength
        dwave2 = np.diff(spectrograph.second_order_ratio(
            dispname, np.array([wave1 - 1, wave1 + 1]))[0])[0] / 2
        assert np.isclose(_ratio[0], ratio * dwave2, rtol=0.05), \
            f'{dispname}: the ratio at {wave2} Angstrom should be {ratio}, ' \
            f'not {_ratio[0] / dwave2:.3f}'
    for dispname in ['R500B', 'R1000R', 'R300R', 'R2500V']:
        assert spectrograph.second_order_ratio(dispname, np.array([7000.0])) == (None, None), \
            f'the second-order light of {dispname} has not been measured'


def test_second_order_other_spectrographs():
    """No second-order light is known for the other spectrographs."""
    spectrograph = load_spectrograph('keck_kcwi')
    assert spectrograph.second_order_onset('BL') is None, 'there should be no onset'
    assert spectrograph.second_order_ratio('BL', 5000.0) == (None, None), \
        'there should be no ratio'


@pytest.mark.parametrize('name', GTC)
@pytest.mark.parametrize('dispname', ['R300B', 'R1000B'])
@pytest.mark.parametrize('slope', [-4.0, 2.0])
@pytest.mark.parametrize('nspec', [None, 2])
def test_tweak_standard_second_order(name, dispname, slope, nspec):
    """The second-order light must be removed from the standard star, for any
    spectral shape, and the contaminated wavelengths must be used.
    """
    wave, counts, ivar, first = _standard_star(dispname, slope)
    gpm = np.ones(wave.size, dtype=bool)
    inp = [wave, counts, ivar, gpm]
    if nspec is not None:
        # Several spectra
        inp = [np.column_stack([arr]*nspec) for arr in inp]
    copy = [arr.copy() for arr in inp]
    meta = {'DISPNAME': dispname, 'AIRMASS': 1.06}
    spectrograph = load_spectrograph(name)
    wave_blue, wave_red = spectrograph.standard_wave_limits(dispname)
    out = spectrograph.tweak_standard(*inp, meta)
    assert all(np.array_equal(a, b) for a, b in zip(inp, copy)), 'the input should not change'
    for i in range(1 if nspec is None else nspec):
        _wave, _counts, _ivar, _gpm = [
            arr if nspec is None else arr[:,i] for arr in out[:4]
        ]
        used = (wave >= wave_blue) & (wave <= wave_red)
        assert np.array_equal(_gpm, used), f'{wave_blue}-{wave_red} Angstrom should be used'
        assert np.all(_wave[~used] == 0) and np.array_equal(_wave[used], wave[used]), \
            'the wavelengths that are not used should be zero, and the others should not change'
        assert np.allclose(_counts[used], first[used], rtol=2e-3), \
            'the second-order light should be subtracted'
        red = used & (wave > ONSET[dispname])
        assert np.all(_ivar[red] < ivar[red]) and np.all(_ivar[red] > 0), \
            'the errors should include those of the second-order light'
        assert np.array_equal(_ivar[used & ~red], ivar[used & ~red]), \
            'the errors should only change where second-order light is subtracted'


def test_tweak_standard_already_subtracted():
    """The second-order light must not be subtracted twice."""
    wave, counts, ivar, _ = _standard_star('R300B', -4.0)
    gpm = np.ones(wave.size, dtype=bool)
    spectrograph = load_spectrograph('gtc_maat')
    hdr = fits.Header(dict(DISPNAME='R300B', AIRMASS=1.06, SECORDER=True))
    meta = spectrograph.parse_spec_header(hdr)
    assert meta.get('SECORDER') is True, 'the SECORDER card should be read from the header'
    _, _counts, _ivar, _gpm, _ = spectrograph.tweak_standard(wave, counts, ivar, gpm, meta)
    assert np.array_equal(_gpm, (wave >= 3400.0) & (wave <= 9400.0)), \
        'the full range should be used'
    assert np.array_equal(_counts[_gpm], counts[_gpm]), 'the counts should not change'
    assert np.array_equal(_ivar[_gpm], ivar[_gpm]), 'the errors should not change'


def test_tweak_standard_gap():
    """The contaminated pixels without a correction, because the light that
    arrives there in second order is not in the spectrum, must not be used.
    """
    # The spectra taken with R1000B and MAAT start at 3616 Angstrom
    wave, counts, ivar, first = _standard_star('R1000B', -4.0, wave_min=3605.0)
    gpm = np.ones(wave.size, dtype=bool)
    meta = {'DISPNAME': 'R1000B', 'AIRMASS': 1.06}
    spectrograph = load_spectrograph('gtc_maat')
    _wave, _counts, _, _gpm, _ = spectrograph.tweak_standard(wave, counts, ivar, gpm, meta)
    wave2, _ = spectrograph.second_order_ratio('R1000B', wave)
    gap = (wave > 6300.0) & (wave2 < wave[0])
    assert 6750 < np.max(wave[gap]) < 6850, 'the gap should end at ~6800 Angstrom'
    assert np.array_equal(_gpm, (wave <= 7750.0) & ~gap), \
        'only the clean and the corrected wavelengths should be used'
    assert np.all(_wave[gap] > 0), \
        'the gap should be masked, but it is not the end of the spectrum'
    assert np.allclose(_counts[_gpm], first[_gpm], rtol=2e-3), \
        'the second-order light should be subtracted outside the gap'


def test_tweak_standard_without_blue_light(caplog):
    """If most of the light that arrives in second order is not in the
    spectrum, the contaminated part is not used.
    """
    wave, counts, ivar, _ = _standard_star('R300B', -4.0, wave_min=3800.0)
    meta = {'DISPNAME': 'R300B', 'AIRMASS': 1.06}
    spectrograph = load_spectrograph('gtc_maat')
    gpm = np.ones(wave.size, dtype=bool)
    with caplog.at_level('WARNING', logger='pypeit'):
        _wave, _counts, _, _gpm, _ = spectrograph.tweak_standard(wave, counts, ivar, gpm, meta)
    assert any('cannot be corrected' in m for m in caplog.messages), 'a warning is expected'
    assert np.array_equal(_gpm, wave <= 6500.0), 'only the clean part should be used'
    assert np.all(_wave[~_gpm] == 0), 'the contaminated wavelengths should be set to zero'
    assert np.array_equal(_counts[_gpm], counts[_gpm]), 'the clean part should not change'
    # The user decides which pixels to use
    _gpm = spectrograph.tweak_standard(
        wave, counts, ivar, gpm, meta, trim_std_pixs=[10, 20]
    )[3]
    assert np.array_equal(np.where(_gpm)[0], np.arange(10, wave.size - 20)), \
        'the pixels selected by the user should be used'


def test_tweak_standard_warnings(caplog):
    """A high airmass must give a warning, because the second-order image of the
    star can be outside the extraction aperture.  For long-slit data, there
    must be a warning that the targets are not corrected.
    """
    wave, counts, ivar, _ = _standard_star('R300B', -4.0)
    gpm = np.ones(wave.size, dtype=bool)
    for name, airmass, expected in [
        ('gtc_maat', 1.06, []), ('gtc_maat', 1.2, []), ('gtc_maat', 1.5, ['second-order image']),
        ('gtc_osiris_plus', 1.06, ['only been subtracted from the standard star'])
    ]:
        caplog.clear()
        with caplog.at_level('WARNING', logger='pypeit'):
            load_spectrograph(name).tweak_standard(
                wave, counts, ivar, gpm, {'DISPNAME': 'R300B', 'AIRMASS': airmass}
            )
        assert len(caplog.messages) == len(expected) \
            and all(text in m for text, m in zip(expected, caplog.messages)), \
            f'{name}, airmass {airmass}: expected {expected}, not {caplog.messages}'


@pytest.mark.parametrize('name', GTC)
@pytest.mark.parametrize('dispname, limits', [
    ('R500B', (3400.0, 6500.0)), ('R300R', (4800.0, 9300.0)), ('R500R', (4800.0, 9300.0)),
    ('R1000R', (0.0, 9100.0)), ('R2500V', (0.0, np.inf))
])
def test_grisms_without_correction(name, dispname, limits):
    """The wavelength range used for the standard stars, and their counts, must
    not change for the grisms without a correction.
    """
    wave, counts, ivar, _ = _standard_star('R300B', -4.0)
    gpm = np.ones(wave.size, dtype=bool)
    _, _counts, _ivar, _gpm, _ = load_spectrograph(name).tweak_standard(
        wave, counts, ivar, gpm, {'DISPNAME': dispname, 'AIRMASS': 1.06}
    )
    assert np.array_equal(_gpm, (wave >= limits[0]) & (wave <= limits[1])), \
        'wrong wavelength range'
    assert np.array_equal(_counts[_gpm], counts[_gpm]), 'the counts should not change'
    assert np.array_equal(_ivar[_gpm], ivar[_gpm]), 'the errors should not change'


@pytest.mark.parametrize('dispname, sens_max, second_order_range, expected, not_expected', [
    # Not flux calibrated
    ('R300B', None, None, ['"subtract_second_order = True"', 'off by default',
                           'If this is a standard star'], []),
    ('R500B', None, None, ['NOT been subtracted', 'no correction for this grism'],
     ['subtract_second_order']),
    ('R300B', None, (6500.0, 9780.0), ['has been subtracted from the datacube at 6500-9780'],
     ['NOT']),
    # Sensitivity functions that stop at the limit
    ('R300B', 6500.0, None, ['To calibrate them, remake the sensitivity function'], []),
    ('R500B', 6500.0, None, ['These wavelengths are masked'], ['remake']),
    ('R1000R', 9100.0, None, ['These wavelengths are masked'], ['remake']),
    # Sensitivity functions that include the contaminated wavelengths
    ('R300B', 9400.0, None, ['"subtract_second_order = True"', 'off by default',
                             'accounted for in the sensitivity function'], ['If this is']),
    ('R1000B', 7750.0, (6820.0, 7770.0),
     ['has been subtracted from the datacube at 6820-7770', 'NOT been subtracted at 6300-6820',
      'accounted for in the sensitivity function'], ['off by default']),
    ('R1000R', 9770.0, None, ['NOT been subtracted', 'NOT been accounted for in the sensitivity'],
     ['subtract_second_order'])
])
def test_second_order_warnings(dispname, sens_max, second_order_range, expected, not_expected):
    """The user must be told whether the second-order light is accounted for,
    and how to subtract it.
    """
    wave, voxel = {'wave': (3000.0, 9780.0)}, {'wave': 2.5}
    sens_range = None if sens_max is None else {'sens.fits': (3400.0, sens_max)}
    spectrograph = load_spectrograph('gtc_maat')
    messages = spectrograph.warnings_coadd_datacube(
        dispname, wave, wave, voxel, sens_range=sens_range, second_order_range=second_order_range
    )
    assert sum('econd-order light' in m for m in messages) == 1, \
        'there should be one warning about second-order light'
    for text in expected:
        assert text in messages[-1], f'"{text}" should be in the warning: {messages[-1]}'
    for text in not_expected:
        assert text not in messages[-1], f'"{text}" should not be in the warning: {messages[-1]}'
    # No warning if the contaminated wavelengths are not in the datacube
    messages = spectrograph.warnings_coadd_datacube(
        dispname, {'wave': (3400.0, 6000.0)}, wave, voxel, sens_range=sens_range
    )
    assert len(messages) == 0, f'no warnings were expected below 6000 Angstrom, not {messages}'


def test_polyorder():
    """The larger range of R300B needs a higher polynomial order."""
    for name in GTC:
        for dispname, polyorder in [('R300B', 18), ('R500B', 13)]:
            # Header of a file written by PypeIt
            hdr = fits.Header(dict(
                PIPELINE='PYPEIT', DISPNAME=dispname, IDNAME='OsirisLongSlitSpectroscopy'
            ))
            par = load_spectrograph(name).config_specific_par([hdr])
            assert par['sensfunc']['polyorder'] == polyorder, \
                f'{name} {dispname}: the polynomial order should be {polyorder}'


# ---------------------------------------------------------------------------
# Correction of datacubes, pixel by pixel
# ---------------------------------------------------------------------------

def _synthetic_slices():
    """
    Simulate an R300B frame of an extended source, with curved slices and tilted
    lines of constant wavelength.

    Returns
    -------
    dict
        The arguments of :func:`~pypeit.core.datacube.second_order_light`.
    second : `numpy.ndarray`_
        The second-order light in the image.
    """
    nspec, nspat = 2000, 110
    row, col = np.meshgrid(np.arange(nspec), np.arange(nspat), indexing='ij')
    spec = np.arange(nspec) / nspec
    left = np.column_stack([8.3 + 6 * spec**2, 60.1 + 5 * spec])
    right = left + np.column_stack([36 + 1.5 * spec, 37 - spec])
    spat_id = np.array([27, 81])
    image, second = np.zeros((nspec, nspat)), np.zeros((nspec, nspat))
    wave, dwave = np.zeros((nspec, nspat)), np.zeros((nspec, nspat))
    slitid_img = np.zeros((nspec, nspat), dtype=int)
    spectrograph = load_spectrograph('gtc_maat')
    for s in range(2):
        length = (right - left)[:,s][row]
        frac = (col - left[:,s][row]) / length
        this_row = row + (2 - s) * (frac - 0.5) + 1.5 * (frac - 0.5)**2
        this_wave = 3200 + 3.2 * this_row + 1e-5 * this_row**2
        this_dwave = 3.2 + 2e-5 * this_row
        wave2, ratio = spectrograph.second_order_ratio('R300B', this_wave)
        onslit = (frac >= 0) & (frac <= 1)
        for img, lam, factor in [(image, this_wave, 1.0), (second, wave2, ratio)]:
            # The profile along the slice depends on the wavelength
            flux = 100 * (lam / 5000)**-3 \
                * (1 + 3 * np.exp(-0.5 * ((frac - 0.4 - 3e-5 * (lam - 5000)) / 0.12)**2))
            img[onslit] = (factor * flux * this_dwave / length)[onslit]
        wave[onslit], dwave[onslit] = this_wave[onslit], this_dwave[onslit]
        slitid_img[onslit] = spat_id[s]
    wave2, ratio = spectrograph.second_order_ratio('R300B', wave)
    second[wave < 6500.0] = 0.0
    return dict(
        image=image + second, var=np.ones(image.shape), gpm=slitid_img > 0, wave=wave,
        dwave=dwave, slitid_img=slitid_img, left=left, right=right, spat_id=spat_id,
        wave2=np.where(wave > 6500.0, wave2, 0.0), ratio=ratio
    ), second


def test_second_order_light():
    """The second-order light must be predicted at each position of a slice."""
    inp, second = _synthetic_slices()
    model, var, predicted, bad = datacube.second_order_light(**inp)
    contaminated = inp['wave'] > 6500.0
    assert np.sum(contaminated) > 20000, 'the test needs many contaminated pixels'
    assert not np.any(bad), 'there are no bad pixels'
    assert np.array_equal(predicted, contaminated), \
        'all contaminated pixels, and only these, should have a prediction'
    assert np.all(model[~predicted] == 0) and np.all(var[~predicted] == 0), \
        'the prediction should be zero for the pixels that are not contaminated'
    error = np.abs(model[predicted] / second[predicted] - 1)
    assert np.percentile(error, 98) < 0.01, \
        'the second-order light should be predicted to 1 percent'
    # At the edges of the slices, the nearest pixel is used
    assert np.max(error) < 0.1, 'the error should be less than 10 percent in all pixels'
    assert abs(np.sum(model) / np.sum(second) - 1) < 1e-3, \
        'the total second-order light should be predicted to 0.1 percent'


def test_second_order_light_variance():
    """The variance of the prediction must be that of noisy images."""
    inp, second = _synthetic_slices()
    rng = np.random.default_rng(42)
    noise = rng.normal(size=inp['image'].shape)
    _, var, predicted, _ = datacube.second_order_light(**inp)
    model, _, _, _ = datacube.second_order_light(**{**inp, 'image': noise})
    chi = model[predicted] / np.sqrt(var[predicted])
    assert abs(np.std(chi) - 1) < 0.02, f'the errors are wrong by a factor of {np.std(chi):.3f}'


def test_second_order_light_bad_pixels():
    """Bad pixels must not be used, and the pixels that depend on them must be
    flagged.  Pixels for which the blue light is not in the image have no
    prediction, but they are not bad.
    """
    inp, second = _synthetic_slices()
    # A large and a small defect, at wavelengths that also arrive in second order
    gpm = inp['gpm'].copy()
    gpm[200:210,20:30] = False
    gpm[300,25] = False
    image = np.where(gpm, inp['image'], 1e6)
    model, _, predicted, bad = datacube.second_order_light(
        **{**inp, 'image': image, 'gpm': gpm}
    )
    assert 100 < np.sum(bad) < 300, f'{np.sum(bad)} pixels depend on the large defect'
    assert not np.any(bad & predicted), 'a pixel cannot have a prediction and be bad'
    assert np.allclose(model[predicted], second[predicted], rtol=0.1), \
        'the bad pixels should not be used'
    # Only wavelengths above 3700 Angstrom
    onslit = inp['wave'] > 3700.0
    _, _, predicted, bad = datacube.second_order_light(**{
        **inp, 'slitid_img': inp['slitid_img'] * onslit, 'gpm': inp['gpm'] & onslit
    })
    assert not np.any(bad), 'there are no bad pixels'
    assert abs(np.min(inp['wave2'][predicted]) - 3700.0) < 15.0, \
        'there should be a prediction only if the blue light is in the image'
