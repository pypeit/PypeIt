"""
Tests of the setup GUI that need no raw data: the parameter model, and the log window,
run offscreen.
"""
import pytest
from qtpy.QtCore import QSettings
from qtpy.QtCore import Qt

from pypeit import log
from pypeit.gui.setup_gui import controller
from pypeit.gui.setup_gui import model
from pypeit.gui.setup_gui import view
from pypeit.spectrographs.util import load_spectrograph


@pytest.fixture(scope='session')
def qapp_args():
    """
    Override pytest-qt's QApplication arguments, to run without a display.
    """
    return ['pytest', '-platform', 'offscreen']


class MockFileDialog:
    """
    Stand-in for the GUI's file dialogs that returns :attr:`mock_response` and counts
    how often it is shown.
    """
    mock_response = view.DialogResponses.CANCEL
    selected_path = None
    call_count = 0

    def __init__(self, *args, **kwargs):
        pass

    def show(self):
        self.__class__.call_count += 1
        return self.mock_response

    @classmethod
    def create_save_location_dialog(cls, *args, **kwargs):
        return MockFileDialog()


def test_pypeit_params_proxy(qtmodeltester):
    """
    The parameter model shows the user configuration, with its nested sections.
    """
    par = load_spectrograph('shane_kast_blue').default_pypeit_par()
    user_cfg = [
        '[rdx]', 'spectrograph = shane_kast_blue', '[reduce]', '[[findobj]]', 'snr_thresh = 5.0',
        '[calibrations]', 'bpm_usebias = True', '[[biasframe]]', 'frametype = bias',
        '[[[process]]]', 'combine = median'
    ]
    proxy = model.PypeItParamsProxy(par, user_cfg)

    # Qt's tester covers the basics
    qtmodeltester.check(proxy)
    assert proxy.data(proxy.index(0, 1)) is None, 'A section should have no value'
    rdx = proxy.index(0, 0)
    assert proxy.data(proxy.index(0, 1, rdx)) == 'shane_kast_blue', (
        'The [rdx] spectrograph should be shane_kast_blue'
    )
    findobj = proxy.index(0, 0, proxy.index(1, 0))
    assert proxy.data(proxy.index(0, 1, findobj)) == '5.0', (
        'The [reduce][[findobj]] snr_thresh should be 5.0'
    )
    assert not proxy.index(0, 0, proxy.index(1, 1)).isValid(), (
        'A value should have no children'
    )

    # Header data
    assert proxy.headerData(0, Qt.Orientation.Horizontal, Qt.DisplayRole) == 'Setting', (
        'The first column should be the setting'
    )
    assert proxy.headerData(1, Qt.Orientation.Horizontal, Qt.DisplayRole) == 'Value', (
        'The second column should be the value'
    )
    assert proxy.headerData(1, Qt.Orientation.Vertical, Qt.DisplayRole) == 2, (
        'The rows should be numbered from 1'
    )
    assert proxy.headerData(1, Qt.Orientation.Vertical, Qt.DecorationRole) is None, (
        'The rows should have no decoration'
    )


def test_log_window(qapp, qtbot, tmp_path, monkeypatch):
    """
    The log window shows the messages of the GUI's verbosity, and saves them.
    """
    monkeypatch.chdir(tmp_path)
    # Save the history to a local ini file, not the user's home directory or registry
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(
        QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / 'config_user.ini')
    )
    QSettings.setPath(
        QSettings.Format.IniFormat, QSettings.Scope.SystemScope,
        str(tmp_path / 'config_system.ini')
    )
    c = controller.SetupGUIController(qapp, verbosity=1)
    main_window = c.main_window
    monkeypatch.setattr(controller, 'display_error', lambda parent, message: None)
    qtbot.addWidget(main_window)
    main_window.show()

    main_window.viewLogAction.trigger()
    qtbot.waitUntil(
        lambda: main_window._logWindow is not None and main_window._logWindow.isVisible(),
        timeout=5000
    )
    log_window = main_window._logWindow

    info_msg = 'Info message should appear in verbosity=1'
    debug_msg = 'Debug message should not appear in verbosity=1'
    with qtbot.waitSignal(log_window.textViewer.textChanged, raising=True, timeout=1000):
        log.debug(debug_msg)
        log.info(info_msg)
    log_text = log_window.textViewer.toPlainText()
    assert info_msg in log_text, 'The info message should be shown'
    assert debug_msg not in log_text, 'The debug message should not be shown'

    # Save the log
    log_file = tmp_path / 'test_log_window.log'
    with monkeypatch.context() as m:
        m.setattr('pypeit.gui.setup_gui.text_viewer.FileDialog', MockFileDialog)
        MockFileDialog.call_count = 0
        MockFileDialog.mock_response = view.DialogResponses.ACCEPT
        MockFileDialog.selected_path = str(log_file)
        # Wait for the "log saved" message
        with qtbot.waitSignal(log_window.textViewer.textChanged, raising=True, timeout=10000):
            qtbot.mouseClick(log_window.saveButton, Qt.MouseButton.LeftButton)
    assert MockFileDialog.call_count == 1, 'The save dialog should be shown once'
    assert log_file.is_file(), 'The log should be saved'
    saved = log_file.read_text()
    assert info_msg in saved, 'The saved log should have the info message'
    assert debug_msg not in saved, 'The saved log should not have the debug message'

    with qtbot.waitSignal(log_window.closed, raising=True, timeout=1000):
        qtbot.mouseClick(log_window.closeButton, Qt.MouseButton.LeftButton)
    assert main_window._logWindow is None, 'Closing the log window should remove it'
