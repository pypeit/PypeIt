"""
Module to run tests on WaveCalib and WaveFit
"""
from pathlib import Path
from IPython import embed

import pytest

import numpy as np

from pypeit.core.wavecal import wv_fitting
from pypeit.core import fitting
from pypeit import wavecalib
from pypeit import slittrace
from pypeit.tests.tstutils import data_output_path
from pypeit.core.wavecal import waveio, wvutils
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


def _constant_fwhm_slits():
    """Three vertical slits; the middle one failed its wavelength calibration."""
    nspec, nspat = 40, 60
    left = np.tile([5., 25., 45.], (nspec, 1))
    slits = slittrace.SlitTraceSet(left_init=left, right_init=left + 10., binspec=1,
                                   binspat=1, pypeline='Fiber', nspat=nspat,
                                   PYP_SPEC='dummy')
    slits.mask[1] = slits.bitmask.turn_on(slits.mask[1], 'BADWVCALIB')
    return slits


def test_build_fwhmimg_constant_fits_match_per_slit_evaluation():
    """
    The lookup used for constant FWHM fits gives each good slit its own value,
    as per-slit evaluation does, and leaves bad slits and gaps at zero.
    """
    slits = _constant_fwhm_slits()
    fits = [fitting.PypeItFit(fitc=np.array([[value]]), func='legendre2d', minx=0.,
                              maxx=39., minx2=0., maxx2=1.)
            for value in (2.5, 3.0, 3.5)]
    waveCalib = wavecalib.WaveCalib(fwhm_map=np.asarray(fits), nslits=slits.nslits,
                                    spat_ids=slits.spat_id)
    tilts = np.zeros((slits.nspec, slits.nspat))

    fwhmimg = waveCalib.build_fwhmimg(tilts, slits)

    slitmask = slits.slit_img(pad=1)
    expected = np.zeros_like(tilts)
    for i in (0, 2):
        inslit = slitmask == slits.spat_id[i]
        spec, spat = np.where(inslit)
        expected[inslit] = fits[i].eval(spec, np.full(spec.size, 0.5))
    np.testing.assert_array_equal(fwhmimg, expected)
    assert np.all(fwhmimg[slitmask == slits.spat_id[1]] == 0.)


def test_wave_diagnostics_without_line_ids():
    """An imported solution with a wavelength map but no line IDs."""
    wave = np.r_[np.nan, np.linspace(4000., 5000., 9)]
    imported = wv_fitting.WaveFit(232, wave_soln=wave, cen_wave=4500., cen_disp=125.)
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([imported]), nslits=1,
                                    spat_ids=np.asarray([232]))

    diag = waveCalib.wave_diagnostics()

    assert diag['minWave'][0] == 4000.
    assert diag['maxWave'][0] == 5000.
    assert diag['Nlin'][0] == 0
    assert diag['IDs_Wave_cov(%)'][0] == 0.


def test_wave_diagnostics_without_fits():
    waveCalib = wavecalib.WaveCalib(wv_fits=np.asarray([], dtype=object), nslits=0,
                                    spat_ids=np.asarray([], dtype=int))
    assert len(waveCalib.wave_diagnostics()) == 0
