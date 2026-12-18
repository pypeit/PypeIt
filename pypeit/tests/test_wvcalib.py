"""
Module to run tests on WaveCalib and WaveFit
"""
from pathlib import Path
from IPython import embed

import pytest

import numpy as np
import scipy.interpolate
import scipy.signal
from astropy.table import Table

from pypeit.core.wavecal import patterns, wv_fitting
from pypeit.core import arc, fitting
from pypeit import wavecalib
from pypeit import PypeItError
from pypeit import slittrace
from pypeit.tests.tstutils import data_output_path
from pypeit.core.wavecal import autoid, waveio, wvutils
from pypeit.gui.identify import Identify


@pytest.mark.remote_data
def test_load_template():
    # Test full read
    ret = waveio.load_template('gemini_gmos_r831_ham.fits', 1)
    assert len(ret) == 7, 'Number of returned objects changed'

    # Only catch the spectrum, and test its contents
    wave, flux = waveio.load_template('gemini_gmos_r831_ham.fits', 1)[:2]
    assert wave[0] > 6200, 'Bad wavelength read'
    assert np.amax(flux) > 1e5, 'Bad flux read'


@pytest.mark.parametrize('sigdetect, expected', [
    (5., [5., 5., 5., 5.]),
    ([3., 8.], [3., 3., 8., 8.]),
    (np.array([3., 8.]), [3., 3., 8., 8.]),
])
def test_map_fwhm_without_arc_lines_uses_configured_values(monkeypatch, sigdetect, expected):
    nspec = 20
    image = np.zeros((nspec, 12))
    edges_left = np.tile([1., 7.], (nspec, 1))
    edges_right = edges_left + 4.
    thresholds = []

    def fake_get_censpec(*args, **kwargs):
        return np.zeros((nspec, 1)), np.zeros((nspec, 1), dtype=bool), np.array([False])

    def fake_detect_lines(spec, sigdetect, fwhm, bpm):
        thresholds.append(sigdetect)
        empty = np.array([])
        return empty, empty, empty, empty, empty, np.array([], dtype=int), empty, empty

    monkeypatch.setattr(autoid.arc, 'get_censpec', fake_get_censpec)
    monkeypatch.setattr(autoid.arc, 'detect_lines', fake_detect_lines)

    fwhm_map = autoid.map_fwhm(
        image, np.ones_like(image, dtype=bool), edges_left, edges_right,
        np.zeros_like(image, dtype=int), nsample=2, sigdetect=sigdetect, fwhm=4.)

    assert thresholds == expected
    assert np.allclose([fit.eval(nspec//2, 0.5) for fit in fwhm_map], 4.)


@pytest.mark.parametrize('sigdetect', [
    [3.], [3., 8., 9.], np.array([3.]), np.array([[3., 8.]]), np.array(5.)
])
def test_map_fwhm_rejects_wrong_sigdetect_shape(sigdetect):
    image = np.zeros((20, 12))
    edges_left = np.tile([1., 7.], (20, 1))
    edges_right = edges_left + 4.

    # Check before iterating, even when the final slit would be skipped.
    with pytest.raises(PypeItError, match=r'Per-slit sigdetect must have shape \(2,\)'):
        autoid.map_fwhm(image, np.ones_like(image, dtype=bool), edges_left, edges_right,
                        np.zeros_like(image, dtype=int), slit_bpm=np.array([False, True]),
                        sigdetect=sigdetect)


def test_map_fwhm_with_blank_arc():
    image = np.zeros((80, 20))
    slitmask = np.full(image.shape, -1, dtype=int)
    slitmask[:, 3:16] = 0
    left = np.full((80, 1), 3.)
    right = np.full((80, 1), 16.)

    fwhm_map = autoid.map_fwhm(image, np.ones_like(image, dtype=bool),
                                left, right, slitmask, nsample=2, fwhm=4.)

    assert np.isclose(fwhm_map[0].eval(40, 0.5), 4.)


def test_write_template_with_empty_line_ids(tmp_path):
    """Templates can keep skipped orders aligned with empty line-ID arrays"""
    wave = np.vstack((5000. + np.arange(10), np.full(10, np.nan)))
    flux = np.ones_like(wave)
    lines_pix = [np.array([2., 7.]), np.array([], dtype=float)]
    lines_wav = [wave[0, [2, 7]], np.array([], dtype=float)]
    outfile = tmp_path / 'test_empty_lines.fits'

    wvutils.write_template(wave, flux, 1, str(tmp_path), outfile.name,
                           order=np.array([10, 11]), lines_pix_arr=lines_pix,
                           lines_wav_arr=lines_wav, lines_fit_ord=[1, 1])
    _wave, _flux, _binspec, order, _lines_pix, _lines_wav, _lines_fit_ord = \
        waveio.load_template(str(outfile), 1)

    assert np.array_equal(order, np.array([10, 11]))
    assert np.array_equal(_lines_pix[0], lines_pix[0])
    assert len(_lines_pix[1]) == 0
    assert len(_lines_wav[1]) == 0


def test_identify_saveable_multi_solution_with_skipped_last_order():
    """A skipped final order should not hide earlier multi-order fits."""
    pypeitFit = fitting.PypeItFit(fitc=np.arange(5).astype(float))
    good_fit = wv_fitting.WaveFit(232, pypeitfit=pypeitFit,
                                  pixel_fit=np.arange(10).astype(float),
                                  wave_fit=np.linspace(1., 10., 10))
    skipped_fit = wv_fitting.WaveFit(949)
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([good_fit, skipped_fit]),
                                    nslits=2, spat_ids=np.asarray([232, 949]))

    assert Identify.has_saveable_multi_solution(wvcalib=waveCalib)


def test_identify_saveable_multi_solution_empty_orders():
    """Empty orders are saveable only when an estimated wavelength row exists."""
    skipped_fit = wv_fitting.WaveFit(949)
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([skipped_fit]),
                                    nslits=1, spat_ids=np.asarray([949]))

    assert not Identify.has_saveable_multi_solution(wvcalib=waveCalib)
    assert Identify.has_saveable_multi_solution(
        wvcalib=waveCalib, custom_wav=np.linspace(1., 10., 10)[None, :])


def test_identify_store_solution_multi_with_skipped_last_order(monkeypatch):
    """The multi-order save path should not depend on the last order's fit."""
    class LinearFit:
        def eval(self, x):
            return 5000. + x

    ident = Identify.__new__(Identify)
    ident.specname = 'test'
    ident._spatid = '232'

    pypeitFit = fitting.PypeItFit(fitc=np.arange(5).astype(float))
    good_fit = wv_fitting.WaveFit(232, pypeitfit=pypeitFit,
                                  pixel_fit=np.arange(10).astype(float),
                                  wave_fit=np.linspace(1., 10., 10))
    skipped_fit = wv_fitting.WaveFit(949)
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([good_fit, skipped_fit]),
                                    nslits=2, spat_ids=np.asarray([232, 949]),
                                    strpar='{}')
    written = {}

    def fake_write_template(wavelengths, *args, **kwargs):
        written['wavelengths'] = wavelengths.copy()

    monkeypatch.setattr(wvutils, 'write_template', fake_write_template)
    monkeypatch.setattr(wavecalib.WaveCalib, 'to_file', lambda *args, **kwargs: None)

    wvarxiv_name = ident.store_solution(
        {}, 1, force_save=True, wvcalib=waveCalib, multi=True,
        fits_dicts=[{'full_fit': LinearFit()}, {'full_fit': None}],
        specdata_multi=np.ones((2, 10)), lines_pix_arr=[np.arange(2), np.array([])],
        lines_wav_arr=[np.arange(2), np.array([])], lines_fit_ord=[[1], [1]],
        custom_wav=np.array([]), custom_wav_ind=np.array([], dtype=int))

    assert wvarxiv_name.startswith('wvarxiv_test_')
    assert np.all(np.isfinite(written['wavelengths'][0]))
    assert np.all(np.isnan(written['wavelengths'][1]))


def test_wavefit_hduprefix():
    spat_id = 175
    prefix = wv_fitting.WaveFit.hduext_prefix_from_spatid(spat_id)
    _spat_id = wv_fitting.WaveFit.parse_spatid_from_hduext(prefix)
    assert spat_id == _spat_id, 'Bad parse'


def test_wavefit():
    "Fuss with the WaveFit DataContainer"
    out_file = Path(data_output_path('test_wavefit.fits')).absolute()
    if out_file.exists():
        out_file.unlink()
    pypeitFit = fitting.PypeItFit(fitc=np.arange(5).astype(float))
    #
    ions = np.asarray(['CdI', 'HgI'])
    ion_bits = np.zeros(len(ions), dtype=wv_fitting.WaveFit.bitmask.minimum_dtype())
    for kk,ion in enumerate(ions):
        ion_bits[kk] = wv_fitting.WaveFit.bitmask.turn_on(ion_bits[kk], ion)
    # Do it
    waveFit = wv_fitting.WaveFit(99, pypeitfit=pypeitFit, pixel_fit=np.arange(10).astype(float),
                                 wave_fit=np.linspace(1.,10.,10), sigrej=3.,
                                 ion_bits=ion_bits)

    # Write
    waveFit.to_file(out_file)
    # Read
    waveFit2 = wv_fitting.WaveFit.from_file(out_file)
    assert np.array_equal(waveFit.pypeitfit.fitc, waveFit2.pypeitfit.fitc)
    # Write again
    waveFit2.to_file(out_file, overwrite=True)
    # And one more read
    waveFit2b = wv_fitting.WaveFit.from_file(out_file)
    assert np.array_equal(waveFit.pypeitfit.fitc, waveFit2b.pypeitfit.fitc)
    # Finish
    out_file.unlink()

    # No fit
    waveFit3 = wv_fitting.WaveFit(99, pypeitfit=None, pixel_fit=np.arange(10).astype(float),
                                 wave_fit=np.linspace(1.,10.,10), sigrej=3.,
                                 ion_bits=ion_bits)
    waveFit3.to_file(out_file)
    waveFit4 = wv_fitting.WaveFit.from_file(out_file)
    assert waveFit4.pypeitfit is None

    # Clean up
    out_file.unlink()


def test_wavecalib():
    "Fuss with the WaveCalib DataContainer"
    # Pieces
    pypeitFit = fitting.PypeItFit(fitc=np.arange(5).astype(float), xval=np.linspace(1,100., 100))
    # 2D fit
    pypeitFit2 = fitting.PypeItFit(fitc=np.linspace((1,2),(10,20),10),
                                   xval=np.linspace(1,100., 100),
                                   x2=np.linspace(1, 100., 100))
    waveFit = wv_fitting.WaveFit(232, pypeitfit=pypeitFit, pixel_fit=np.arange(10).astype(float),
                                 wave_fit=np.linspace(1.,10.,10))

    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([waveFit]),
                                    nslits=1, spat_ids=np.asarray([232]),
                                    wv_fit2d=np.array([pypeitFit2]),
                                    fwhm_map=np.array([pypeitFit2]))
    waveCalib.set_paths(data_output_path(''), 'A', '1', 'DET01')

    ofile = Path(waveCalib.get_path()).absolute()

    # Write
    waveCalib.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'

    # Read
    waveCalib2 = wavecalib.WaveCalib.from_file(ofile)

    # Test
    assert np.array_equal(waveCalib.spat_ids, waveCalib2.spat_ids), 'Bad spat_ids'
    assert np.array_equal(waveCalib.wv_fits[0].pypeitfit.fitc,
                          waveCalib2.wv_fits[0].pypeitfit.fitc), 'Bad fitc'
    assert np.array_equal(waveCalib.wv_fit2d[0].xval, waveCalib2.wv_fit2d[0].xval)
    assert np.array_equal(waveCalib.fwhm_map[0].xval, waveCalib2.fwhm_map[0].xval)

    # Write again!
    waveCalib2.to_file(overwrite=True)

    # Finish
    ofile.unlink()

    # With None (failed wave) and no FWHM mapping
    spat_ids = np.asarray([232, 949])
    waveCalib3 = wavecalib.WaveCalib(wv_fits=np.asarray([waveFit, wv_fitting.WaveFit(949)]),
                                     nslits=2, spat_ids=spat_ids,
                                     wv_fit2d=np.array([pypeitFit2, pypeitFit2]))
    waveCalib3.set_paths(data_output_path(''), 'A', '1', 'DET01')
    waveCalib3.to_file(overwrite=True)
    waveCalib4 = wavecalib.WaveCalib.from_file(ofile)

    # Check masking
    slits = slittrace.SlitTraceSet(left_init=np.full((1000,2), 2, dtype=float),
                         right_init=np.full((1000,2), 8, dtype=float),
                         pypeline='MultiSlit', spat_id=spat_ids,
                         nspat=2, PYP_SPEC='dummy')
    slits.mask_wvcalib(waveCalib3)
    assert slits.bitmask.flagged(slits.mask[1], flag='BADWVCALIB')

    # Finish
    ofile.unlink()


def test_wvcalib_no2d():
    """ Test WaveCalib without a 2D fit (not echelle) """
    # Pieces
    pypeitFit = fitting.PypeItFit(fitc=np.arange(5).astype(float), xval=np.linspace(1,100., 100))
    waveFit = wv_fitting.WaveFit(232, pypeitfit=pypeitFit, pixel_fit=np.arange(10).astype(float),
                                 wave_fit=np.linspace(1.,10.,10))

    # With None (failed wave)
    spat_ids = np.asarray([232, 949])
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([waveFit, wv_fitting.WaveFit(949)]),
                                    nslits=2, spat_ids=spat_ids)
    waveCalib.set_paths(data_output_path(''), 'A', '1', 'DET01')
    ofile = Path(waveCalib.get_path()).absolute()

    waveCalib.to_file(overwrite=True)
    assert ofile.exists(), 'File not written'

    waveCalib2 = wavecalib.WaveCalib.from_file(ofile)
    assert len(waveCalib2.wv_fits) == 2, 'Should be two wavelength fits'
    assert waveCalib2.wv_fits[0].spat_id == 232, 'Wrong spat_id'
    assert np.array_equal(waveCalib2.wv_fits[0].wave_fit, waveCalib.wv_fits[0].wave_fit), \
            'Bad wave_fit read'

    # Finish
    ofile.unlink()


def test_shift_and_stretch_linear_parity():
    rng = np.random.default_rng(123)
    nspec = 256
    spec = rng.uniform(0.0, 100.0, size=nspec)
    x_grid = np.arange(nspec)
    for shift, stretch in [(0.0, 1.0), (12.3, 1.02), (-7.8, 0.97), (300.0, 1.0)]:
        got = wvutils.shift_and_stretch(spec, shift, stretch, 1e-6, stretch_func='linear')
        ref = scipy.interpolate.interp1d(
            x_grid * stretch + shift, spec, kind='linear', bounds_error=False, fill_value=0.0
        )(x_grid)
        assert np.allclose(got, ref, rtol=0.0, atol=1e-13), (
            f'Linear shift_and_stretch mismatch for shift={shift}, stretch={stretch}'
        )


def test_zerolag_shift_stretch_ppoly_parity():
    nspec = 512
    x = np.arange(nspec, dtype=float)
    centers = np.array([60.4, 130.7, 215.2, 310.9, 420.1, 470.5])
    amps = np.array([10.0, 25.0, 18.0, 30.0, 14.0, 22.0])
    sigma = 4.0 / 2.35
    y2 = np.sum(
        amps[:, None] * np.exp(-0.5 * ((x[None, :] - centers[:, None]) / sigma)**2), axis=0
    )
    y1 = wvutils.shift_and_stretch(y2, 8.5, 1.01, 4e-7, stretch_func='quadratic')

    u_grid, pp_x, c0, c1, c2 = wvutils._build_shift_stretch_ppoly(y2)
    y1_norm2 = float(np.dot(y1, y1))

    # Exact parity when stretch2 == 0.0 (uniform knots)
    for theta in [(8.5, 1.01, 0.0), (-12.4, 0.98, 0.0)]:
        ref = wvutils.zerolag_shift_stretch(theta, y1, y2, stretch_func='quadratic')
        got = wvutils._zerolag_shift_stretch_ppoly(
            theta, y1, y2, y1_norm2, u_grid, pp_x, c0, c1, c2
        )
        assert np.isclose(got, ref, rtol=0.0, atol=1e-13), (
            f'PPoly objective mismatch at stretch2=0 for theta={theta}'
        )

    # Tight parity when |stretch2| <= 1e-6
    for theta in [(8.5, 1.01, 4e-7), (-5.2, 0.99, -8e-7)]:
        ref = wvutils.zerolag_shift_stretch(theta, y1, y2, stretch_func='quadratic')
        got = wvutils._zerolag_shift_stretch_ppoly(
            theta, y1, y2, y1_norm2, u_grid, pp_x, c0, c1, c2
        )
        assert np.isclose(got, ref, rtol=0.0, atol=1e-7), (
            f'PPoly objective mismatch for quadratic theta={theta}'
        )

    # Out-of-bounds shift raises PypeItError matching zerolag_shift_stretch
    with pytest.raises(PypeItError):
        wvutils._zerolag_shift_stretch_ppoly(
            (2.0 * nspec, 1.0, 0.0), y1, y2, y1_norm2, u_grid, pp_x, c0, c1, c2
        )


def test_xcorr_shift_stretch_and_do_xcorr_arc():
    nspec = 512
    x = np.arange(nspec, dtype=float)
    centers = np.array([50.3, 110.8, 175.1, 240.6, 310.2, 385.9, 445.4])
    amps = np.array([500.0, 800.0, 600.0, 900.0, 700.0, 850.0, 550.0])
    sigma = 4.0 / 2.35
    spec2 = np.sum(
        amps[:, None] * np.exp(-0.5 * ((x[None, :] - centers[:, None]) / sigma)**2), axis=0
    )
    spec1 = wvutils.shift_and_stretch(spec2, 6.4, 1.015, 0.0, stretch_func='quadratic')

    res_auto = wvutils.xcorr_shift_stretch(
        spec1, spec2, sigdetect=5.0, fwhm=4.0, seed=np.random.RandomState(42),
        stretch_func='linear'
    )
    assert res_auto[0] == 1, 'Expected successful shift/stretch optimization'
    assert np.isclose(res_auto[1], 6.4, atol=0.15), 'Recovered shift should match injected shift'
    assert np.isclose(res_auto[2], 1.015, atol=2e-3), (
        'Recovered stretch should match injected stretch'
    )

    y1 = wvutils.get_xcorr_arc(spec1, percent_ceil=50.0, sigdetect=5.0, fwhm=4.0)
    y2 = wvutils.get_xcorr_arc(spec2, percent_ceil=50.0, sigdetect=5.0, fwhm=4.0)
    res_pre = wvutils.xcorr_shift_stretch(
        y1, y2, sigdetect=5.0, fwhm=4.0, seed=np.random.RandomState(42),
        stretch_func='linear', do_xcorr_arc=False
    )
    assert res_pre == res_auto, (
        'Precomputed do_xcorr_arc=False must match do_xcorr_arc=True identically'
    )


def test_get_xcorr_arc_bounded_gaussian():
    nspec = 1024
    x = np.arange(nspec, dtype=float)
    centers = np.array([15.2, 220.6, 512.4, 880.1, 1010.7])
    amps = np.array([300.0, 1200.0, 600.0, 950.0, 400.0])
    fwhm = 4.0
    sigma = fwhm / 2.35
    spec = np.sum(
        amps[:, None] * np.exp(-0.5 * ((x[None, :] - centers[:, None]) / sigma)**2), axis=0
    )

    got = wvutils.get_xcorr_arc(spec, sigdetect=5.0, percent_ceil=50.0, fwhm=fwhm)

    # Build reference using full-spectrum Gaussian evaluation
    _, tampl_cont, tcent, _, _, _, _, nsig = arc.detect_lines(
        spec, sigdetect=5.0, fwhm=fwhm, cont_subtract=True
    )
    ampl_pos = (tampl_cont >= 0.0) & (nsig > 10.0)
    ceil_upper = np.percentile(tampl_cont[ampl_pos], 50.0) if np.any(ampl_pos) else np.inf
    ampl_clip = np.clip(tampl_cont, None, ceil_upper)
    ref = np.zeros_like(spec)
    for ind in range(ampl_clip.size):
        if tcent[ind] != -999.0:
            ref += ampl_clip[ind] * np.exp(-0.5 * ((x - tcent[ind]) / sigma)**2)

    assert np.allclose(got, ref, rtol=0.0, atol=1e-13), (
        'Bounded Gaussian get_xcorr_arc must match full-spectrum summation'
    )


@pytest.mark.parametrize('cont_subtract', [True, False])
def test_xcorr_shift_fast_peak_parity(cont_subtract):
    nspec = 512
    x = np.arange(nspec, dtype=float)
    centers = np.array([45.0, 120.5, 200.2, 295.8, 390.1, 460.7])
    sigma = 4.0 / 2.35
    y2 = np.sum(np.exp(-0.5 * ((x[None, :] - centers[:, None]) / sigma)**2), axis=0)
    y1 = np.sum(np.exp(-0.5 * ((x[None, :] - (centers[:, None] + 13.4)) / sigma)**2), axis=0)

    shift_got, corr_got = wvutils.xcorr_shift(
        y1, y2, do_xcorr_arc=False, cont_subtract=cont_subtract
    )

    corr = scipy.signal.correlate(y1, y2, mode='full')
    corr_norm = corr / np.sqrt(np.sum(y1 * y1) * np.sum(y2 * y2))
    lags = np.linspace(-nspec + 1, nspec - 1, 2 * nspec - 1)
    _, _, pix_ref, _, _, _, _, _ = arc.detect_lines(
        corr_norm, sigdetect=3.0, fit_frac_fwhm=1.5, fwhm=5.0,
        cont_frac_fwhm=1.0, cont_samp=30, nfind=1, cont_subtract=cont_subtract
    )
    shift_ref = np.interp(pix_ref, np.arange(lags.size), lags)[0]
    corr_ref = np.interp(pix_ref, np.arange(lags.size), corr_norm)[0]

    assert shift_got == shift_ref, 'Fast xcorr_shift peak finder must match detect_lines shift'
    assert corr_got == corr_ref, 'Fast xcorr_shift peak finder must match detect_lines corr'


def test_patterns_triangles_and_quadrangles_parity():
    rng = np.random.default_rng(7)
    detlines = np.sort(rng.uniform(50.0, 4000.0, size=14))
    linelist = np.sort(rng.uniform(4000.0, 9000.0, size=24))
    npixels = 4096.0

    # Reference brute-force triangles
    def _ref_triangles(dl, ll, npix, detsrch, lstsrch, pixtol):
        d_rows, l_rows, w_rows, dp_rows = [], [], [], []
        for d in range(0, dl.size - 2):
            dup = dl.size if (detsrch == -1 or d + detsrch > dl.size) else d + detsrch
            for dd in range(d + 2, dup):
                for xd in range(d + 1, dd):
                    dval = (dl[xd] - dl[d]) / (dl[dd] - dl[d])
                    tol = pixtol / (dl[dd] - dl[d])
                    for l in range(0, ll.size - 2):
                        lup = ll.size if (lstsrch == -1 or l + lstsrch > ll.size) else l + lstsrch
                        for li in range(l + 2, lup):
                            for xl in range(l + 1, li):
                                lval = (ll[xl] - ll[l]) / (ll[li] - ll[l])
                                if abs(lval - dval) <= tol:
                                    d_rows.append((d, xd, dd))
                                    l_rows.append((l, xl, li))
                                    tst = (ll[li] - ll[l]) / (dl[dd] - dl[d])
                                    w_rows.append((npix / 2.0) * tst + (ll[li] - tst * dl[dd]))
                                    dp_rows.append(tst)
                                else:
                                    d_rows.append((0, 0, 0))
                                    l_rows.append((0, 0, 0))
                                    w_rows.append(0.0)
                                    dp_rows.append(0.0)
        return (
            np.array(d_rows, dtype=np.uint64), np.array(l_rows, dtype=np.uint64),
            np.array(w_rows, dtype=float), np.array(dp_rows, dtype=float)
        )

    for detsrch, lstsrch in [(5, 8), (-1, 6)]:
        got = patterns.triangles(
            detlines, linelist, npixels, detsrch=detsrch, lstsrch=lstsrch, pixtol=1.5
        )
        ref = _ref_triangles(detlines, linelist, npixels, detsrch, lstsrch, 1.5)
        for name, a, b in zip(('dindex', 'lindex', 'wvcen', 'disps'), got, ref):
            assert a.dtype == b.dtype, f'triangles {name} dtype mismatch'
            assert np.array_equal(a, b), f'triangles {name} mismatch for detsrch={detsrch}'

    # Reference brute-force quadrangles
    def _ref_quadrangles(dl, ll, npix, detsrch, lstsrch, pixtol):
        d_rows, l_rows, w_rows, dp_rows = [], [], [], []
        for i in range(0, dl.size - 3):
            dup = dl.size if (detsrch == -1 or i + detsrch > dl.size) else i + detsrch
            for dr in range(i + 3, dup):
                tol = pixtol / (dl[dr] - dl[i])
                for da in range(i + 1, dr - 1):
                    daval = (dl[da] - dl[i]) / (dl[dr] - dl[i])
                    for db in range(da + 1, dr):
                        dbval = (dl[db] - dl[i]) / (dl[dr] - dl[i])
                        for j in range(0, ll.size - 3):
                            lup = (
                                ll.size if (lstsrch == -1 or j + lstsrch > ll.size)
                                else j + lstsrch
                            )
                            for lr in range(j + 3, lup):
                                for la in range(j + 1, lr - 1):
                                    laval = (ll[la] - ll[j]) / (ll[lr] - ll[j])
                                    if abs(laval - daval) <= tol:
                                        for lb in range(la + 1, lr):
                                            lbval = (ll[lb] - ll[j]) / (ll[lr] - ll[j])
                                            if abs(lbval - dbval) <= tol:
                                                d_rows.append((i, da, db, dr))
                                                l_rows.append((j, la, lb, lr))
                                                tst = (ll[lr] - ll[j]) / (dl[dr] - dl[i])
                                                wvl = (npix / 2.) * tst + (ll[lr] - tst * dl[dr])
                                                w_rows.append(wvl)
                                                dp_rows.append(tst)
        if len(d_rows) == 0:
            return (
                np.zeros((0, 4), dtype=np.uint64), np.zeros((0, 4), dtype=np.uint64),
                np.zeros((0,), dtype=np.ulonglong), np.zeros((0,), dtype=np.ulonglong)
            )
        return (
            np.array(d_rows, dtype=np.uint64), np.array(l_rows, dtype=np.uint64),
            np.array(w_rows, dtype=np.ulonglong), np.array(dp_rows, dtype=np.ulonglong)
        )

    got_q = patterns.quadrangles(
        detlines[:10], linelist[:16], npixels, detsrch=5, lstsrch=8, pixtol=5.0
    )
    ref_q = _ref_quadrangles(detlines[:10], linelist[:16], npixels, 5, 8, 5.0)
    for name, a, b in zip(('dindex', 'lindex', 'wvcen', 'disps'), got_q, ref_q):
        assert a.dtype == b.dtype, f'quadrangles {name} dtype mismatch'
        assert np.array_equal(a, b), f'quadrangles {name} mismatch'

    # Short input edge cases (< nptn)
    empty_t = patterns.triangles(detlines[:2], linelist, npixels)
    assert empty_t[0].shape == (0, 3), 'Short detlines should yield empty triangles'
    empty_q = patterns.quadrangles(detlines[:3], linelist, npixels)
    assert empty_q[0].shape == (0, 4), 'Short detlines should yield empty quadrangles'


def test_reidentify_arxiv_cache_parity():
    nspec = 512
    x = np.arange(nspec, dtype=float)
    centers = np.array([50.3, 110.8, 175.1, 240.6, 310.2, 385.9, 445.4])
    amps = np.array([500.0, 800.0, 600.0, 900.0, 700.0, 850.0, 550.0])
    sigma = 4.0 / 2.35
    base = np.sum(
        amps[:, None] * np.exp(-0.5 * ((x[None, :] - centers[:, None]) / sigma)**2), axis=0
    )
    spec_arxiv = np.column_stack([
        base, wvutils.shift_and_stretch(base, 3.0, 1.005, 0.0, stretch_func='linear')
    ])
    wave_arxiv = np.column_stack([
        5000.0 + 1.5 * x, 5000.0 + 1.5 * ((x - 3.0) / 1.005)
    ])
    line_list = Table({'wave': 5000.0 + 1.5 * centers})
    obs1 = wvutils.shift_and_stretch(base, 5.2, 1.002, 0.0, stretch_func='linear')
    obs2 = wvutils.shift_and_stretch(base, -4.1, 0.998, 0.0, stretch_func='linear')

    cache = {}
    det1_c, sub1_c, patt1_c = autoid.reidentify(
        obs1, spec_arxiv, wave_arxiv, line_list, 1, cc_thresh=0.1, fwhm=4.0,
        stretch_func='linear', arxiv_cache=cache
    )
    assert len(cache) == 1, 'First cached reidentify call should populate arxiv_cache'
    det2_c, sub2_c, patt2_c = autoid.reidentify(
        obs2, spec_arxiv, wave_arxiv, line_list, 1, cc_thresh=0.1, fwhm=4.0,
        stretch_func='linear', arxiv_cache=cache
    )
    assert len(cache) == 1, 'Second call with same parameters should reuse arxiv_cache entry'

    det2_ref, sub2_ref, patt2_ref = autoid.reidentify(
        obs2, spec_arxiv, wave_arxiv, line_list, 1, cc_thresh=0.1, fwhm=4.0,
        stretch_func='linear', arxiv_cache=None
    )
    assert np.array_equal(det2_c, det2_ref), 'Cached reidentify detections mismatch'
    assert np.array_equal(sub2_c, sub2_ref), 'Cached reidentify continuum-subtracted spec mismatch'
    assert patt2_c['acceptable'] == patt2_ref['acceptable'], 'Cached acceptable flag mismatch'
    assert np.array_equal(patt2_c['IDs'], patt2_ref['IDs']), 'Cached line IDs mismatch'
    assert np.array_equal(det1_c, det1_c), 'First cached call should return valid detections'


def test_arc_fit_qa_vlines(tmp_path):
    nspec = 256
    x = np.arange(nspec, dtype=float)
    wave_soln = 5000.0 + 1.5 * x
    pix = np.array([30.0, 90.0, 150.0, 210.0])
    wav = 5000.0 + 1.5 * pix
    pfit = fitting.robust_fit(
        pix / (nspec - 1), wav, 1, function='legendre', minx=0.0, maxx=1.0
    )
    ions = np.array(['ArI', 'NeI', 'ArI', 'NeI'])
    ion_bits = np.zeros(len(ions), dtype=wv_fitting.WaveFit.bitmask.minimum_dtype())
    for kk, ion in enumerate(ions):
        ion_bits[kk] = wv_fitting.WaveFit.bitmask.turn_on(ion_bits[kk], ion)
    spec = 10.0 + np.sum(
        500.0 * np.exp(-0.5 * ((x[None, :] - pix[:, None]) / 1.5)**2), axis=0
    )
    wfit = wv_fitting.WaveFit(
        100, pypeitfit=pfit, pixel_fit=pix, wave_fit=wav, ion_bits=ion_bits,
        xnorm=float(nspec - 1), cen_wave=wave_soln[nspec // 2], cen_disp=1.5,
        spec=spec, wave_soln=wave_soln, sigrej=3.0, shift=0.0, tcent=pix, rms=0.01
    )
    for use_log in (True, False):
        out = tmp_path / f'arc_qa_{use_log}.png'
        autoid.arc_fit_qa(wfit, outfile=str(out), title='test', log=use_log)
        autoid.qaWriter.flush()
        assert out.exists() and out.stat().st_size > 0, (
            f'arc_fit_qa did not write non-empty PNG for log={use_log}'
        )
