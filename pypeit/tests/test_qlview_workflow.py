"""
Tests of the quicklook viewer's workflow logic: the AB-pair controls, the
automatic selection of a single slit, and the status report.

The plugin needs a running Ginga viewer, so these tests bind the QLView
methods under test to small stand-in plugins.
"""
import os
# Let Qt initialize without a display.  This must be set before any Qt import.
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import json
import logging

import ginga.toolkit
import pytest

# Choose the Ginga GUI toolkit before importing the viewer's widgets; see
# test_qlview_spectrographs.py.
ginga.toolkit.use('qt')

from pypeit.display.qlview import spectrograph_support
from pypeit.display.qlview.state import QLViewState

_LOGGER = logging.getLogger(__name__)


class _Widget:
    """Stand-in for a Ginga widget that records what is set on it."""
    def __init__(self, text=''):
        self.enabled, self.tooltip, self.text = None, None, text
    def set_enabled(self, val): self.enabled = val
    def set_tooltip(self, val): self.tooltip = val
    def set_text(self, val): self.text = val
    def get_text(self): return self.text


# ---------------------------------------------------------------------------
# AB-pair controls
# ---------------------------------------------------------------------------

def _ab_plugin():
    """A stand-in plugin with the spectrograph-switching and AB-pair logic."""
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    Q = qlview.QLView

    class _Plugin:
        _set_spectrograph = Q._set_spectrograph
        _can_detect_ab_pair = Q._can_detect_ab_pair
        _update_ab_controls = Q._update_ab_controls
        detect_ab_pair_cb = Q.detect_ab_pair_cb
        logger = _LOGGER
        def __init__(self):
            self.state = QLViewState()
            # As in QLView.__init__, the button does not exist before the GUI
            # is built
            self.detect_ab_btn = None
            self._set_spectrograph('keck_deimos')
    return _Plugin()


def test_ab_controls_follow_spectrograph():
    plugin = _ab_plugin()
    assert plugin.detect_ab_btn is None, 'Switching before the GUI is built should not fail'

    plugin.detect_ab_btn = _Widget()
    for name, enabled in [('keck_mosfire', True), ('shane_kast_blue', False),
                          ('keck_mosfire', True), ('keck_deimos', False)]:
        plugin._set_spectrograph(name)
        assert plugin.detect_ab_btn.enabled is enabled, \
                f'Detect AB Pair should be {"enabled" if enabled else "disabled"} for {name}'
        if enabled:
            assert 'Scan the raw directory' in plugin.detect_ab_btn.tooltip, \
                    f'The tooltip for {name} should describe the search'
        else:
            label = spectrograph_support.label(name)
            assert label in plugin.detect_ab_btn.tooltip \
                    and 'enter the B frame path' in plugin.detect_ab_btn.tooltip, \
                    f'The tooltip for {name} should explain how to give a B frame'


def test_detect_ab_pair_without_dither_metadata(monkeypatch):
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')

    def _no_thread(*args, **kwargs):
        raise AssertionError('No search should be started')
    monkeypatch.setattr(qlview.threading, 'Thread', _no_thread)

    plugin = _ab_plugin()
    plugin._set_spectrograph('shane_kast_blue')
    plugin.b_frame_entry = _Widget(text='/raw/b2.fits')
    plugin.state.ab_partner_filepath = '/raw/b2.fits'
    plugin.detect_ab_pair_cb(None)
    assert plugin.b_frame_entry.text == '/raw/b2.fits', \
            'A B frame entered by hand should be kept'
    assert plugin.state.ab_partner_filepath == '/raw/b2.fits', \
            'A B frame entered by hand should still be used'


# ---------------------------------------------------------------------------
# Slit selection after rendering
# ---------------------------------------------------------------------------

class _Overlay:
    """Stand-in for SlitOverlay that records the highlighted slits."""
    def __init__(self, keys):
        self.keys, self.active = keys, []
    def build(self, slitsets, canvas, slit_names=None, show_labels=False):
        return {key: object() for key in self.keys}
    def activate(self, key, canvas): self.active.append(key)
    def deactivate(self, key, canvas): self.active.remove(key)


class _Canvas:
    def delete_all_objects(self): pass


class _CheckBox:
    def get_state(self): return False


def _render_plugin(qtbot, monkeypatch, slit_keys):
    """A stand-in plugin with the slit-rendering logic; *slit_keys* are rendered."""
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    from ginga.qtw import Widgets as GWidgets
    Q = qlview.QLView
    # No version mismatches and no setup configuration
    monkeypatch.setattr(qlview, 'check_calib_versions', lambda path, prefixes=None: [])
    monkeypatch.setattr(qlview, 'read_pypeit_setup_config', lambda path, name, log: {})

    class _Plugin:
        render_slits_cb = Q.render_slits_cb
        slit_list_box_cb = Q.slit_list_box_cb
        logger = _LOGGER
        def __init__(self):
            self.state = QLViewState()
            self.spectrograph = spectrograph_support.load_qlview_spectrograph('shane_kast_blue')
            self.slit_canvas = _Canvas()
            self.overlay = _Overlay(slit_keys)
            self.show_labels_box = _CheckBox()
            self.slit_list_box = GWidgets.ComboBox()
            qtbot.addWidget(self.slit_list_box.get_widget())
            self._slit_combo_keys = []
            self._rendered_cal_config = {}
        def _current_calib_dirs(self): return ('/cal/shane_kast_blue_A',
                                               '/cal/shane_kast_blue_A/Calibrations')
        def open_slits_files(self, path): return {'01': object()}
        def _build_slit_names(self, slitsets): return {}
        def _warn_outdated_calibrations(self, *args, **kwargs):
            raise AssertionError('No calibrations should be reported as outdated')
    return _Plugin()


def test_single_slit_selected(qtbot, monkeypatch):
    plugin = _render_plugin(qtbot, monkeypatch, ['S175'])
    plugin.render_slits_cb(None)
    assert plugin.state.active_slit_key == 'S175', \
            'The only slit should be selected after rendering'
    assert plugin.overlay.active == ['S175'], 'The only slit should be highlighted'
    assert plugin.slit_list_box.get_text() == 'S175', \
            'The slit list should show the selected slit'


def test_multiple_slits_not_selected(qtbot, monkeypatch):
    plugin = _render_plugin(qtbot, monkeypatch, ['S100', 'S200'])
    # A slit selected in a previous rendering
    plugin.state.active_slit_key = 'S999'
    plugin.render_slits_cb(None)
    assert plugin.state.active_slit_key is None, \
            'With several slits, none should be selected, and an old selection should be cleared'
    assert plugin.overlay.active == [], 'No slit should be highlighted'
    assert plugin._slit_combo_keys == ['S100', 'S200'], 'Both slits should be listed'


# ---------------------------------------------------------------------------
# Status report
# ---------------------------------------------------------------------------

def _status_plugin(qtbot):
    """A stand-in plugin with the status report and the reductions list."""
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    from ginga.qtw import Widgets as GWidgets
    Q = qlview.QLView

    class _Plugin:
        status = Q.status
        _can_detect_ab_pair = Q._can_detect_ab_pair
        _current_calib_dirs = Q._current_calib_dirs
        _make_reduction_row = Q._make_reduction_row
        _set_reduction_status = Q._set_reduction_status
        _update_reduction_summary = Q._update_reduction_summary
        logger = _LOGGER
        def __init__(self):
            self.state = QLViewState()
            self.spectrograph = spectrograph_support.load_qlview_spectrograph('shane_kast_blue')
            self.reduced_text_entry = _Widget()
            self._slit_combo_keys = []
            self.vbox_reductions = GWidgets.VBox()
            self.reduction_summary_label = GWidgets.Label('No reductions yet')
            qtbot.addWidget(self.vbox_reductions.get_widget())
            self.reduction_control_elements = {}
            self._trace_canvases, self._trace_timers = {}, {}
            self._trace_paths, self._trace_last_exten = {}, {}
    return _Plugin()


def test_status_initial(qtbot, tmp_path):
    plugin = _status_plugin(qtbot)
    # While browsing, the raw path is the directory being shown
    plugin.state.raw_filepath = f'{tmp_path}/*'
    status = plugin.status()
    assert status == {
        'instrument': 'shane_kast_blue', 'raw_file': None, 'b_frame': None,
        'detect_ab_enabled': False, 'calib_set': None, 'redux_path': '', 'slits': [],
        'selected_slit': None, 'reductions': {}
    }, 'Before a file is opened, the status should report only the instrument; the ' \
       'directory being browsed is not a raw file'


def test_status_reports_state(qtbot, tmp_path):
    plugin = _status_plugin(qtbot)
    setup_dir = tmp_path / 'shane_kast_blue_A'
    (setup_dir / 'Calibrations').mkdir(parents=True)
    raw_file = tmp_path / 'b27.fits.gz'
    raw_file.write_text('')
    plugin.state.raw_filepath = str(raw_file)
    plugin.state.reduced_filepath = str(setup_dir)
    plugin.state.redux_path = str(tmp_path / 'redux')
    plugin._slit_combo_keys = ['S175']
    plugin.state.active_slit_key = 'S175'
    plugin._make_reduction_row('DET01_175_120000', 'S175', '/raw/b27.fits.gz', '12:00:00')
    plugin._make_reduction_row('DET01_175_120500', 'S175', '/raw/b28.fits.gz', '12:05:00')
    control = plugin.reduction_control_elements['DET01_175_120000']
    control['spec1d_path'] = '/redux/DET01_175_120000/Science/spec1d_b27.fits'
    plugin._set_reduction_status('DET01_175_120000', 'done', 'Done')

    status = plugin.status()
    assert json.loads(json.dumps(status)) == status, 'The status should be JSON-serializable'
    assert status['calib_set'] == str(setup_dir), 'The selected calibration set should be given'
    assert status['raw_file'] == str(raw_file), 'The displayed raw file should be given'
    assert status['slits'] == ['S175'] and status['selected_slit'] == 'S175', \
            'The slits and the selected slit should be given'
    assert status['reductions'] == {
        'DET01_175_120000': {
            'status': 'done', 'text': 'Done', 'slit': 'S175', 'raw_file': '/raw/b27.fits.gz',
            'spec1d_path': '/redux/DET01_175_120000/Science/spec1d_b27.fits',
            'coadd_path': None
        },
        'DET01_175_120500': {
            'status': 'running', 'text': 'Reducing S175...', 'slit': 'S175',
            'raw_file': '/raw/b28.fits.gz', 'spec1d_path': None, 'coadd_path': None
        }
    }, 'Each reduction should be reported with its status and output'
