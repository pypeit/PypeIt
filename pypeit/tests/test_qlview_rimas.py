"""
Unit tests for the RIMAS quicklook-viewer metadata and image hooks.
"""
import numpy as np
from astropy.io import fits
import pytest

from pypeit import PypeItError
from pypeit.spectrographs.util import load_spectrograph


@pytest.fixture
def rimas_header():
    return fits.Header({
        'INSTRUME': 'RIMAS', 'CAMNAME': 'HK', 'OBJNAME': 'Test target',
        'OBJTYPE': 'science', 'FILTER1': 'Vph30', 'FILTER2': 'Vph300',
        'FILTER3': 'open', 'FILTER4': 'long', 'BINX': 1, 'BINY': 1,
        'DATE-BEG': '2026-03-05T03:00:00', 'EXPTIME': 123., 'FRTIME': 3.,
        'EXPTIMEE': 117., 'DITHTYP': 'ABBA', 'DITHNUM': 2, 'GAIN0': 1.8
    })


@pytest.mark.parametrize('name', ['ldt_rimas_vph', 'ldt_rimas_grism'])
@pytest.mark.parametrize('arm, disperser', [('HK', 'Vph300'), ('YJ', 'Vph30')])
def test_rimas_viewer_metadata(rimas_header, name, arm, disperser):
    spec = load_spectrograph(name)
    rimas_header['CAMNAME'] = arm
    reduced = spec.qlview_reduced_info(rimas_header)
    expected = dict(arm=arm, dispname=disperser, decker="1.2'' long")
    assert reduced == expected, \
        'RIMAS configuration columns should use the correct arm and normalized slit name.'
    assert set(reduced) == set(spec.configuration_keys()), \
        'RIMAS calibration browser columns should cover all configuration keys.'
    raw = spec.qlview_raw_info(rimas_header)
    assert {key: raw[key] for key in expected} == expected, \
        'Raw and reduced headers should display the same RIMAS configuration.'
    assert raw['OBJNAME'] == 'Test target' and raw['idname'] == 'SCIENCE', \
        'The raw browser should show the observer target and normalized image type.'
    assert raw['exptime'] == 120. and raw['binning'] == '1,1', \
        'Raw metadata should use the effective exposure time and spectral/spatial binning.'
    assert raw['DITHTYP'] == 'ABBA' and raw['dithpos'] == 'B', \
        'The raw browser should decode the dither position using the reduction metadata.'
    assert spec.arm is None and spec.decker is None, \
        'Browsing headers must not change configuration state on the spectrograph.'


@pytest.mark.parametrize('date, expected', [
    ('2026-03-05T03:00:00', 120.), ('2026-03-20T03:00:00', 117.)
])
def test_rimas_viewer_effective_exptime(rimas_header, date, expected):
    rimas_header['DATE-BEG'] = date
    info = load_spectrograph('ldt_rimas_vph').qlview_raw_info(rimas_header)
    assert info['exptime'] == expected, \
        'The viewer should follow the date-dependent RIMAS exposure-time correction.'


@pytest.mark.parametrize('name', ['ldt_rimas_vph', 'ldt_rimas_grism'])
def test_rimas_viewer_missing_headers(name):
    spec = load_spectrograph(name)
    info = spec.qlview_raw_info(fits.Header())
    assert all(info[key] == 'N/A' for _, key in spec.qlview_raw_columns()), \
        'Missing RIMAS header cards should show N/A without breaking the file browser.'
    info = spec.qlview_reduced_info(fits.Header({'CAMNAME': 'unknown', 'FILTER2': 'Grism'}))
    assert info['dispname'] == 'N/A', \
        'An unknown arm must not silently select the HK disperser.'


@pytest.mark.parametrize('name, arm, disperser, flipped', [
    ('ldt_rimas_vph', 'YJ', 'Vph30', True),
    ('ldt_rimas_vph', 'YJ', 'Vph300', False),
    ('ldt_rimas_vph', 'HK', 'Vph30', False),
    ('ldt_rimas_vph', 'HK', 'Vph300', True),
    ('ldt_rimas_grism', 'YJ', 'Grism', True),
    ('ldt_rimas_grism', 'HK', 'Grism', True)
])
def test_rimas_viewer_image(rimas_header, tmp_path, name, arm, disperser, flipped):
    spec = load_spectrograph(name)
    rimas_header['CAMNAME'] = arm
    rimas_header['FILTER1' if arm == 'YJ' else 'FILTER2'] = disperser
    data = 100. + np.arange(12)[None,:] + 20. * np.arange(16)[:,None]
    path = tmp_path / 'raw_rimas.fits'
    fits.PrimaryHDU(data, header=rimas_header).writeto(path)
    image = spec.qlview_display_image(path)
    expected = data.T[::-1,:] if flipped else data.T
    assert image.shape == (12,16), 'RIMAS display images should have the spectral axis first.'
    assert np.allclose(image, expected * rimas_header['GAIN0']), \
        'Raw display should apply the arm-specific detector flip and gain without calibrations.'
    assert spec.arm is None and spec.decker is None, \
        'Displaying either detector arm must leave the spectrograph state unchanged.'


def test_rimas_viewer_image_invalid_arm(rimas_header, tmp_path):
    rimas_header['CAMNAME'] = 'unknown'
    path = tmp_path / 'bad_arm.fits'
    fits.PrimaryHDU(np.zeros((4,4)), header=rimas_header).writeto(path)
    with pytest.raises(PypeItError, match='CAMNAME'):
        load_spectrograph('ldt_rimas_vph').qlview_display_image(path)
