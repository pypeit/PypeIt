"""Unit tests for the experimental 4MOST commissioning adapter."""

from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from pypeit import PypeItError, telescopes
from pypeit.par.pypeitpar import TelescopePar
from pypeit.spectrographs.vista_4most import VISTA4MOSTLRSBRedSpectrograph


def _spectrum(fiber, name, column, n=400):
    return SimpleNamespace(
        MASKDEF_ID=fiber, MASKDEF_OBJNAME=name, TRACE_SPAT=np.full(n, float(column)),
        OPT_WAVE=np.linspace(8440., 8859., n), BOX_COUNTS=np.full(n, 1500.),
        OPT_COUNTS=np.full(n, 1400.), BOX_MASK=np.ones(n, dtype=bool),
        OPT_MASK=np.ones(n, dtype=bool), OPT_COUNTS_SIG=np.full(n, 3.),
        OPT_COUNTS_SIG_DET=np.full(n, 2.), OPT_COUNTS_SKY=np.full(n, 80.),
        OPT_COUNTS_IVAR=np.full(n, 1/9), OPT_COUNTS_NIVAR=np.full(n, 1/4)
    )


def test_aperture_calibration_selects_only_bright_isolated_science(monkeypatch):
    monkeypatch.setenv('PYPEIT_4MOST_APERTURE_SCALE', '1.01')
    spec = VISTA4MOSTLRSBRedSpectrograph()
    isolated = _spectrum(1, 'Object', 8)
    bright_left = _spectrum(2, 'Object', 20)
    bright_right = _spectrum(3, 'Object', 26)
    faint = _spectrum(4, 'Object', 40)
    sky = _spectrum(5, 'SKY', 52)
    image = np.zeros((400, 60))
    image[:, [8, 20, 26, 40, 52]] = [1600., 1800., 1500., 200., 1000.]

    spec.calibrate_fiber_aperture([isolated, bright_left, bright_right, faint, sky], image)

    factor = 1.01 * 1500. / 1400.
    np.testing.assert_allclose(isolated.OPT_COUNTS, 1515.)
    np.testing.assert_allclose(isolated.OPT_COUNTS_IVAR, (1/9) / factor**2)
    np.testing.assert_allclose(isolated.OPT_COUNTS_NIVAR, (1/4) / factor**2)
    np.testing.assert_allclose(isolated.OPT_COUNTS_SIG, 3. * factor)
    np.testing.assert_allclose(isolated.OPT_COUNTS_SIG_DET, 2. * factor)
    np.testing.assert_allclose(isolated.OPT_COUNTS_SKY, 80. * factor)
    np.testing.assert_array_equal(isolated.BOX_COUNTS, np.full(400, 1500.))
    np.testing.assert_array_equal(isolated.OPT_MASK, np.ones(400, dtype=bool))
    np.testing.assert_array_equal(isolated.OPT_WAVE, np.linspace(8440., 8859., 400))
    for obj in (bright_left, bright_right, faint, sky):
        np.testing.assert_array_equal(obj.OPT_COUNTS, np.full(400, 1400.))


def test_aperture_calibration_disabled_without_opt_in(monkeypatch):
    monkeypatch.delenv('PYPEIT_4MOST_APERTURE_SCALE', raising=False)
    spec = VISTA4MOSTLRSBRedSpectrograph()
    obj = _spectrum(1, 'Object', 8)
    spec.calibrate_fiber_aperture([obj], np.full((400, 20), 1000.))
    np.testing.assert_array_equal(obj.OPT_COUNTS, np.full(400, 1400.))


@pytest.mark.parametrize('scale', ('0', '-1', 'nan', 'inf', 'invalid'))
def test_aperture_calibration_rejects_invalid_scale(monkeypatch, scale):
    monkeypatch.setenv('PYPEIT_4MOST_APERTURE_SCALE', scale)
    with pytest.raises(PypeItError, match='positive number'):
        VISTA4MOSTLRSBRedSpectrograph().aperture_scale


def test_telescope_is_registered():
    spec = VISTA4MOSTLRSBRedSpectrograph()
    assert isinstance(spec.telescope, telescopes.VISTATelescopePar)
    assert spec.telescope['name'] in TelescopePar.valid_telescopes()


def test_detector_reads_amplifier_gain_and_noise():
    spec = VISTA4MOSTLRSBRedSpectrograph()
    default = spec.get_detector_par(1)
    assert default.numamplifiers == 4
    np.testing.assert_array_equal(default.gain, np.ones(4))

    header = fits.Header()
    for amp in range(1, 5):
        header[f'HIERARCH ESO DET OUT{amp} CONAD'] = 1. + amp / 10
        header[f'HIERARCH ESO DET OUT{amp} RON'] = 2. + amp / 10
    hdu = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(header=header, name='RED_DATA')])
    detector = spec.get_detector_par(1, hdu=hdu)
    np.testing.assert_allclose(detector.gain, [1.1, 1.2, 1.3, 1.4])
    np.testing.assert_allclose(detector.ronoise, [2.1, 2.2, 2.3, 2.4])

    with pytest.raises(PypeItError):
        spec.get_detector_par(2)


def test_frame_types_need_the_red_path_and_exposure_time():
    spec = VISTA4MOSTLRSBRedSpectrograph()
    fitstbl = Table({
        'idname': ['OBJECT', 'BIAS', 'WAVE,DAY,SIMUARC', 'FLAT,DAY', 'OBJECT', 'OBJECT'],
        'decker': ['CCDLRB', 'CCDLRB', 'CCDLRB', 'CCDLRB', 'CCDLRG', 'CCDLRB'],
        'exptime': [1200., 0., 30., 10., 1200., 1200.],
    })
    np.testing.assert_array_equal(spec.check_frame_type('science', fitstbl),
                                  [True, False, False, False, False, True])
    np.testing.assert_array_equal(spec.check_frame_type('science', fitstbl, exprng=[None, 600]),
                                  [False] * 6)
    np.testing.assert_array_equal(spec.check_frame_type('arc', fitstbl),
                                  spec.check_frame_type('tilt', fitstbl))
    np.testing.assert_array_equal(spec.check_frame_type('pixelflat', fitstbl),
                                  [False, False, False, True, False, False])
    assert not spec.check_frame_type('standard', fitstbl).any()


def test_spectrum_header_records_the_aperture_scale(monkeypatch):
    # No slit width or weather: 4MOST spectra do not carry IFU metadata.
    row = {'filename': 'QMOST.fits', 'dispname': 'CCDLRB', 'binning': '1,1'}
    raw = fits.Header({'INSTRUME': '4MOST'})

    monkeypatch.delenv('PYPEIT_4MOST_APERTURE_SCALE', raising=False)
    header = VISTA4MOSTLRSBRedSpectrograph().subheader_for_spec(row, raw, allow_missing=True)
    assert 'APERSCL' not in header
    assert header['INSTRUME'] == '4MOST'

    monkeypatch.setenv('PYPEIT_4MOST_APERTURE_SCALE', '1.05')
    header = VISTA4MOSTLRSBRedSpectrograph().subheader_for_spec(row, raw, allow_missing=True)
    assert header['APERSCL'][0] == 1.05


def test_fibers_need_a_science_frame_first(monkeypatch, tmp_path):
    trace = tmp_path / 'trace.npz'
    np.savez(trace, slit_position=np.array([1, 2]), block=np.array([0, 0]),
             trace=np.zeros((4, 2)), valid_rows=np.ones(4, dtype=bool))
    monkeypatch.setenv('PYPEIT_4MOST_TRACE', str(trace))
    spec = VISTA4MOSTLRSBRedSpectrograph()
    with pytest.raises(PypeItError, match='science frame'):
        spec.identify_fibers_in_block(1, 0, np.array([10., 20.]))
    with pytest.raises(PypeItError, match='science frame'):
        spec.get_fiber_traces(1, [5, 6])

    spec.assignments = {1: (5, 'SKY'), 2: (6, 'target')}
    fibers = spec.identify_fibers_in_block(1, 0, np.array([10., 20.]))
    np.testing.assert_array_equal(fibers['fiber_id'], [5, 6])
    assert spec.get_fiber_traces(1, [6, 5]).shape == (2, 4)


def test_empty_trace_variable_means_no_trace(monkeypatch):
    monkeypatch.setenv('PYPEIT_4MOST_TRACE', '')
    spec = VISTA4MOSTLRSBRedSpectrograph()
    assert not spec.bpm(None, 1, shape=(4, 3)).any()
    with pytest.raises(PypeItError, match='PYPEIT_4MOST_TRACE'):
        spec.trace_calibration
