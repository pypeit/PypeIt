"""
Tests for the controllers of the Setup GUI, without a GUI.
"""
from types import SimpleNamespace

import pytest

from pypeit import PypeItError
from pypeit.gui.setup_gui import controller


@pytest.fixture
def view_files(tmp_path, monkeypatch):
    """
    Stand-in for a metadata controller with two files selected, and the lists
    of the calls made to view them and of the errors shown to the user.
    """
    names = ['a.fits', 'b.fits']
    for name in names:
        (tmp_path / name).touch()
    # The second file is commented out
    metadata = [
        dict(directory=str(tmp_path), filename=names[0]),
        dict(directory=str(tmp_path), filename=f'# {names[1]}')
    ]
    calls, errors = [], []
    monkeypatch.setattr(
        controller.remote, 'connect', lambda **kwargs: calls.append('connect')
    )
    monkeypatch.setattr(controller.subprocess, 'Popen', lambda cmd: calls.append(cmd))
    monkeypatch.setattr(controller, 'display_error', lambda window, msg: errors.append(msg))
    stand_in = SimpleNamespace(
        _view=SimpleNamespace(selectedRows=lambda: [0, 1]),
        _model=SimpleNamespace(
            metadata=metadata, spectrograph=SimpleNamespace(name='keck_deimos')
        ),
        _main_controller=SimpleNamespace(main_window=None)
    )
    return stand_in, calls, errors


def test_view_several_files(view_files, tmp_path):
    stand_in, calls, errors = view_files
    controller.PypeItMetadataController.view_file(stand_in, n=2)
    assert len(errors) == 0, 'No error should be shown to the user'
    assert calls[0] == 'connect', 'The viewer should be started before sending the files'
    assert [cmd[:5] for cmd in calls[1:]] == [
        ['pypeit_view_fits', 'keck_deimos', str(tmp_path / name), '--det', '2']
        for name in ['a.fits', 'b.fits']
    ], 'All the files selected should be shown, including those that are commented out'
    assert all('--no_clear' in cmd for cmd in calls[1:]), \
        'The files should be shown together in the viewer'


@pytest.mark.parametrize('error', [PypeItError('no viewer'), FileNotFoundError('no script')])
def test_view_files_error(view_files, monkeypatch, error):
    stand_in, calls, errors = view_files

    def fail(*args, **kwargs):
        raise error

    if isinstance(error, PypeItError):
        monkeypatch.setattr(controller.remote, 'connect', fail)
    else:
        monkeypatch.setattr(controller.subprocess, 'Popen', fail)
    controller.PypeItMetadataController.view_file(stand_in)
    assert len(errors) == 1 and str(error) in errors[0], \
        'The user should be told why the files cannot be shown'
