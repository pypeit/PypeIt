"""
Tests of :class:`pypeit.core.telluric.Telluric`, with a QSO object model.

The tests need the ``TellPCA_3000_26000_R25000.fits`` telluric grid, which is
downloaded from the PypeIt cache.
"""
import numpy as np
import pytest

from pypeit import __version__
from pypeit import dataPaths
from pypeit.core import telluric


@pytest.fixture
def telluric_model():
    """
    A telluric model of a flat spectrum, with the QSO PCA object model.
    """
    tell_grid = dataPaths.telgrid.get_file_path(
        'TellPCA_3000_26000_R25000.fits', to_pkg='move' if '.dev' in __version__ else None
    )
    wave = np.linspace(8250, 25200, 4400)
    flux = np.ones(wave.size, dtype=float)
    ivar = np.ones(wave.size, dtype=float)
    gpm = np.ones(wave.size, dtype=bool)
    obj_params = {
        'pca_file': 'qso_pca_1200_3100.fits', 'npca': 8, 'z_qso': 7.52, 'delta_zqso': 0.1,
        'lbound_norm': 0.1, 'ubound_norm': 3.0, 'tell_norm_thresh': 0.9,
        'output_meta_keys': ('pca_file', 'npca', 'z_qso', 'delta_zqso', 'lbound_norm',
                             'ubound_norm', 'tell_norm_thresh'),
        'debug_init': False
    }
    return telluric.Telluric(
        wave, flux, ivar, gpm, tell_grid, obj_params, telluric.init_qso_model,
        telluric.eval_qso_model
    )


@pytest.mark.remote_data
def test_telluric_init(telluric_model):
    t = telluric_model
    assert t.model['WAVE'].shape == (1, 4400), 'The wavelength array has the wrong shape'
    assert t.model['TELL_THETA'].shape == (1, 7), (
        'The telluric parameters have the wrong shape'
    )
    assert t.model['OBJ_THETA'].shape == (1, 9), 'The object parameters have the wrong shape'
    assert t.exptime is None, (
        'exptime is not among the object parameters, so it should not be defined'
    )
    assert t.z_qso == 7.52, 'The QSO redshift should be that of the object parameters'


@pytest.mark.remote_data
def test_telluric_io(telluric_model, tmp_path):
    t = telluric_model
    test_file = tmp_path / 'test_telluric.fits'
    t.to_file(str(test_file))
    _t = telluric.Telluric.from_file(str(test_file))
    assert t.telgrid == _t.telgrid, 'The telluric grid file name should survive'
    assert t.pca_file == _t.pca_file, 'The PCA file name should survive'
    assert t.z_qso == _t.z_qso, 'The QSO redshift should survive'
    assert t.model.keys() == _t.model.keys(), 'The model table columns should survive'
    assert np.all(t.model == _t.model), 'The model data should survive'
