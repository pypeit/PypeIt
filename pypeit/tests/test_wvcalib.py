"""
Module to run tests on WaveCalib and WaveFit
"""
from pathlib import Path
from types import SimpleNamespace
from IPython import embed

import pytest

import numpy as np

from pypeit.core.wavecal import wv_fitting
from pypeit.core import fitting
from pypeit import wavecalib
from pypeit import PypeItError
from pypeit import slittrace
from pypeit.tests.tstutils import data_output_path
from pypeit.core.wavecal import autoid, waveio, wvutils
from pypeit.gui.identify import Identify


def test_redo_echelle_orders_without_archive(caplog):
    """Archive-dependent retries should skip methods without archive data."""
    builder = SimpleNamespace(par={'method': 'holy-grail'}, wvc_bpm=np.array([True]))

    assert not wavecalib.BuildWaveCalib.redo_echelle_orders(
        builder, np.array([10]), np.array([1]), np.array([[10]])
    )
    assert builder.wvc_bpm[0]
    assert 'Skipping 1D refit of bad echelle orders for method holy-grail' in caplog.text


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
