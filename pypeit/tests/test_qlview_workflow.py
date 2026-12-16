"""
Tests of the quicklook viewer's workflow logic: the AB-pair controls, the
automatic selection of a single slit, the status report, the config file
(``pypeit_qlview --config``), the label font size, and the "Show 2D" buttons.

The plugin needs a running Ginga viewer, so these tests bind the QLView
methods under test to small stand-in plugins.
"""
import os
# Let Qt initialize without a display.  This must be set before any Qt import.
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import configparser
from types import SimpleNamespace
import json
import logging
from pathlib import Path

import ginga.toolkit
import numpy as np
import pytest

# Choose the Ginga GUI toolkit before importing the viewer's widgets; see
# test_qlview_spectrographs.py.
ginga.toolkit.use('qt')

from pypeit import PypeItError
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
    def build(self, slitsets, canvas, slit_names=None, show_labels=False, fontsize=10.):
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
            self.label_fontsize = 10.
            self._rms_labels = []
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
            'coadd_path': None, 'spec2d_path': None, 'coadd_spec2d_path': None
        },
        'DET01_175_120500': {
            'status': 'running', 'text': 'Reducing S175...', 'slit': 'S175',
            'raw_file': '/raw/b28.fits.gz', 'spec1d_path': None, 'coadd_path': None,
            'spec2d_path': None, 'coadd_spec2d_path': None
        }
    }, 'Each reduction should be reported with its status and output'


# ---------------------------------------------------------------------------
# Config file
# ---------------------------------------------------------------------------

def _config_plugin():
    """A stand-in plugin with the config-file logic; records browsed paths."""
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    Q = qlview.QLView

    class _Plugin:
        load_config = Q.load_config
        create_config_cb = Q.create_config_cb
        set_label_fontsize = Q.set_label_fontsize
        _trace_fontsize = staticmethod(Q._trace_fontsize)
        _expand_path = staticmethod(Q._expand_path)
        logger = _LOGGER
        def __init__(self):
            self.label_fontsize = 10.
            self.slit_canvas = None
            self._rms_labels, self._trace_paths, self._trace_canvases = [], {}, {}
            self.state = QLViewState()
            self.config_file = qlview.CONFIG_FILE
            self.raw_text_entry, self.reduced_text_entry = _Widget(), _Widget()
            self.raw_filter_fits = self.raw_filter_dirs = self.reduced_filter_dirs = True
            self.raw_filter_nonfits = self.reduced_filter_fits = False
            self.reduced_filter_nonfits = False
            self.reduction_timeout = 300.0
            self.browsed = []
        def _browse_and_update(self, path, which_tree):
            self.browsed.append((which_tree, path))
    return _Plugin()


def _write_config(path, **keys):
    config = configparser.ConfigParser(interpolation=None)
    config['DEFAULT'] = keys
    with open(path, 'w') as f:
        config.write(f)


def test_load_config(tmp_path):
    raw, reduced, redux = tmp_path / 'raw', tmp_path / 'reduced', tmp_path / 'redux'
    config_file = tmp_path / 'kast.cfg'
    _write_config(config_file, raw_path=str(raw), reduced_path=str(reduced),
                  redux_path=str(redux), raw_show_nonfits='True', reduction_timeout='123.0')

    plugin = _config_plugin()
    plugin.load_config(str(config_file))
    assert plugin.config_file == config_file, 'The loaded file should become the active file'
    assert plugin.state.redux_path == str(redux), 'The reduction path should be read'
    assert plugin.raw_text_entry.text == str(raw) \
            and plugin.reduced_text_entry.text == str(reduced), \
            'The raw and reduced paths should be shown'
    assert plugin.browsed == [('raw', str(raw)), ('reduced', str(reduced))], \
            'Both file trees should be browsed to the new paths'
    assert plugin.raw_filter_nonfits is True and plugin.reduction_timeout == 123., \
            'The file filters and reduction timeout should be read'


def test_load_config_template(tmp_path):
    # Written by hand, as described in the documentation
    config_file = tmp_path / 'kast.cfg'
    config_file.write_text(f'[DEFAULT]\nraw_path = /plain\nraw_path_template = {tmp_path}/%Y\n')
    plugin = _config_plugin()
    plugin.load_config(str(config_file))
    assert plugin.raw_text_entry.text == plugin._expand_path(f'{tmp_path}/%Y'), \
            'A template key should take precedence over the plain key'


def test_load_config_missing(tmp_path, monkeypatch):
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    # No default config file: the current directory is used
    monkeypatch.setattr(qlview, 'CONFIG_FILE', tmp_path / 'none.cfg')
    monkeypatch.chdir(tmp_path)
    plugin = _config_plugin()
    plugin.load_config()
    assert plugin.raw_text_entry.text == str(tmp_path) \
            and plugin.reduced_text_entry.text == str(tmp_path), \
            'Without a config file, both trees should start in the current directory'

    # A file that does not exist cannot be loaded explicitly
    with pytest.raises(PypeItError, match='Config file not found'):
        plugin.load_config(str(tmp_path / 'missing.cfg'))
    assert plugin.config_file == tmp_path / 'none.cfg', \
            'A failed load should not change the active file'


def test_save_writes_active_config(tmp_path):
    config_file = tmp_path / 'kast.cfg'
    _write_config(config_file, raw_path=str(tmp_path), reduced_path=str(tmp_path),
                  redux_path=str(tmp_path / 'redux'))
    plugin = _config_plugin()
    plugin.load_config(str(config_file))
    # A path with a '%' must also be saved
    plugin.state.redux_path = str(tmp_path / 'other_100%')
    plugin.create_config_cb(None)
    config = configparser.ConfigParser(interpolation=None)
    config.read(config_file)
    assert config['DEFAULT']['redux_path'] == str(tmp_path / 'other_100%'), \
            '"Save Default Config" should write to the loaded config file'


def test_qlview_script_config(tmp_path, monkeypatch):
    from pypeit.display import display
    from pypeit.scripts.qlview import QLViewer
    calls = []
    monkeypatch.setattr(display, 'launch_qlview', lambda config=None: calls.append(config))

    args = QLViewer.get_parser().parse_args([])
    assert args.config is None, 'By default no config file should be given'
    QLViewer.main(args)
    assert calls == [None], 'Without --config, the viewer should use its default file'

    config_file = tmp_path / 'kast.cfg'
    config_file.write_text('[DEFAULT]\n')
    QLViewer.main(QLViewer.get_parser().parse_args(['--config', str(config_file)]))
    assert calls[-1] == config_file, 'The config file should be passed to the viewer'

    with pytest.raises(PypeItError, match='Config file not found'):
        QLViewer.main(QLViewer.get_parser().parse_args(['--config', str(tmp_path / 'no.cfg')]))
    assert len(calls) == 2, 'Ginga should not be started for a missing config file'


class _Shell:
    """Stand-in for the Ginga remote-control shell that records the calls."""
    def __init__(self): self.calls = []
    def add_channel(self, chname): self.calls.append(('add_channel', chname))
    def start_local_plugin(self, chname, plname):
        self.calls.append(('start_local_plugin', plname))
    def call_local_plugin_method(self, chname, plname, method, args, kwargs):
        self.calls.append((method, args))
    def change_channel(self, chname): self.calls.append(('change_channel', chname))


@pytest.mark.parametrize('config, expected', [
    (None, [('add_channel', 'QuickLook'), ('start_local_plugin', 'QLView'),
            ('change_channel', 'QuickLook')]),
    (Path('/cfg/kast.cfg'), [('add_channel', 'QuickLook'), ('start_local_plugin', 'QLView'),
                             ('load_config', ['/cfg/kast.cfg']),
                             ('change_channel', 'QuickLook')]),
])
def test_launch_qlview_config(monkeypatch, config, expected):
    from pypeit.display import display
    shell = _Shell()
    viewer = type('Viewer', (), {'shell': lambda self: shell})()
    monkeypatch.setattr(display, 'connect_to_ginga', lambda **kwargs: viewer)
    display.launch_qlview(config=config)
    assert shell.calls == expected, \
            'The config file should be loaded after the plugin has started'


# --- Label font size ---

def test_load_config_label_fontsize(tmp_path):
    config_file = tmp_path / 'kast.cfg'
    _write_config(config_file, raw_path=str(tmp_path), reduced_path=str(tmp_path),
                  label_fontsize='14')
    plugin = _config_plugin()
    plugin.load_config(str(config_file))
    assert plugin.label_fontsize == 14., 'The label font size should be read'

    _write_config(config_file, raw_path=str(tmp_path), reduced_path=str(tmp_path))
    plugin.load_config(str(config_file))
    assert plugin.label_fontsize == 14., 'A missing label_fontsize should keep the current size'


@pytest.mark.parametrize('value', ['big', '0', '-3', 'nan', ''])
def test_load_config_label_fontsize_invalid(tmp_path, caplog, value):
    config_file = tmp_path / 'kast.cfg'
    _write_config(config_file, raw_path=str(tmp_path), reduced_path=str(tmp_path),
                  label_fontsize=value)
    plugin = _config_plugin()
    with caplog.at_level(logging.WARNING):
        plugin.load_config(str(config_file))
    assert plugin.label_fontsize == 10., f'An invalid size ({value!r}) should be ignored'
    assert 'Invalid label font size' in caplog.text and str(config_file) in caplog.text, \
            'An invalid size should be reported with the config file'


def test_save_label_fontsize(tmp_path):
    config_file = tmp_path / 'kast.cfg'
    _write_config(config_file, raw_path=str(tmp_path), reduced_path=str(tmp_path))
    plugin = _config_plugin()
    plugin.load_config(str(config_file))
    assert plugin.set_label_fontsize('12.5'), 'A valid size should be accepted'
    plugin.create_config_cb(None)
    config = configparser.ConfigParser(interpolation=None)
    config.read(config_file)
    assert config['DEFAULT']['label_fontsize'] == '12.5', \
            '"Save Default Config" should write the label font size'


class _TextCanvas:
    """A stand-in canvas that records what is added and redrawn."""
    def __init__(self):
        self.objects, self.redraws = [], 0
    def add(self, obj, redraw=True):
        self.objects.append(obj)
    def has_object(self, obj):
        return any(o is obj for o in self.objects)
    def delete_object(self, obj, redraw=True):
        self.objects = [o for o in self.objects if o is not obj]
    def update_canvas(self, whence=0):
        self.redraws += 1


def _slittrace(spat_ids, nspec=100):
    """A stand-in SlitTraceSet with vertical slits 20 pixels wide."""
    left = np.tile(np.array(spat_ids, dtype=float) - 10., (nspec, 1))
    return SimpleNamespace(
        spat_id=np.array(spat_ids), left_init=left, right_init=left + 20., nspec=nspec,
        nspat=max(spat_ids) + 20
    )


def test_slit_overlay_fontsize():
    from pypeit.display.qlview.slit_overlay import SlitOverlay
    canvas = _TextCanvas()
    overlay = SlitOverlay(None)
    overlay.build({'01': _slittrace([50, 120])}, canvas, show_labels=False, fontsize=14.)
    assert sorted(overlay.slit_labels) == ['S120', 'S50'], 'Each slit should get a label'
    assert all(label.fontsize == 14. for label in overlay.slit_labels.values()), \
            'The slit labels should use the requested size'

    overlay.set_fontsize(18., canvas)
    assert all(label.fontsize == 18. for label in overlay.slit_labels.values()), \
            'set_fontsize should resize the labels, including hidden ones'
    assert canvas.redraws > 0, 'set_fontsize should redraw the canvas'


def test_trace_fontsize():
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    assert qlview.QLView._trace_fontsize(10.) == 8., \
            'The trace names should be 2 pt smaller than the other labels'
    assert qlview.QLView._trace_fontsize(7.) == 6., 'The trace names should be at least 6 pt'


def test_set_label_fontsize_resizes_labels():
    from ginga.canvas.types.basic import Text
    from pypeit.display.qlview.slit_overlay import SlitOverlay
    plugin = _config_plugin()
    plugin.slit_canvas = _TextCanvas()
    plugin.overlay = SlitOverlay(None)
    plugin.overlay.build({'01': _slittrace([50])}, plugin.slit_canvas, show_labels=True)
    plugin._rms_labels = [Text(5., 12., 'RMS', fontsize=10.)]
    trace_canvas = _TextCanvas()
    plugin._trace_canvases = {'run1': trace_canvas}
    plugin._trace_paths = {'run1': {0: {'path': None, 'label': Text(0., 0., 'obj', fontsize=8.)}}}

    assert plugin.set_label_fontsize(16.), 'A valid size should be accepted'
    assert plugin.label_fontsize == 16., 'The new size should be kept for new labels'
    assert plugin.overlay.slit_labels['S50'].fontsize == 16., 'The slit label should be resized'
    assert plugin._rms_labels[0].fontsize == 16., 'The RMS line should be resized'
    assert plugin._trace_paths['run1'][0]['label'].fontsize == 14., \
            'The trace name should be resized to 2 pt smaller'
    assert trace_canvas.redraws > 0, 'The trace canvas should be redrawn'

    assert not plugin.set_label_fontsize('tiny'), 'An invalid size should be rejected'
    assert plugin._rms_labels[0].fontsize == 16., 'An invalid size should not change the labels'


# ---------------------------------------------------------------------------
# "Show 2D"
# ---------------------------------------------------------------------------

class _Timer:
    """Stand-in for a Ginga timer; the test fires it by hand."""
    def __init__(self):
        self.callbacks, self.delay, self.cancelled = [], None, False
    def add_callback(self, name, cb): self.callbacks.append(cb)
    def set(self, delay): self.delay = delay
    def cancel(self): self.cancelled = True
    def fire(self):
        self.delay = None
        for cb in self.callbacks:
            cb(self)


class _Viewer:
    """Stand-in for the reference viewer: channels and the RC plugin port."""
    def __init__(self, channels, port=12345):
        self.channels, self.deleted = list(channels), []
        rc = SimpleNamespace(port=port)
        self.gpmon = SimpleNamespace(get_plugin=lambda name: rc)
    def get_channel_names(self): return list(self.channels)
    def delete_channel(self, chname):
        self.deleted.append(chname)
        self.channels.remove(chname)


class _Proc:
    """Stand-in for a subprocess.Popen object with a scripted exit status."""
    def __init__(self, returncodes):
        self.returncodes = list(returncodes)
    def poll(self):
        return self.returncodes.pop(0) if len(self.returncodes) > 1 else self.returncodes[0]


def _spec2d_plugin(qtbot, monkeypatch, channels, returncodes=(0,)):
    """
    The status stand-in plugin plus the "Show 2D" logic.  ``subprocess.Popen``
    is replaced; the commands run are recorded in ``plugin.popen``.
    """
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    from pypeit.display.qlview.backends import LocalFileBrowserBackend
    Q = qlview.QLView
    plugin = _status_plugin(qtbot)
    for name in ['show_spec2d_cb', '_check_spec2d_display', '_rc_port',
                 '_check_reduction_complete']:
        setattr(type(plugin), name, getattr(Q, name))
    type(plugin).spec2d_channel_names = staticmethod(Q.spec2d_channel_names)
    plugin.fv = _Viewer(channels)
    plugin.timers = []
    def _make_timer():
        plugin.timers.append(_Timer())
        return plugin.timers[-1]
    plugin.fitsimage = SimpleNamespace(make_timer=_make_timer)
    plugin._spec2d_procs = {}
    plugin.file_backend = LocalFileBrowserBackend()
    plugin.reduction_timers, plugin.reduction_start_times = {}, {}
    plugin.reduction_timeout, plugin.reduction_cadence = 300., 5.
    plugin.popen = []
    def _popen(cmd, stdout=None, stderr=None, cwd=None):
        plugin.popen.append(dict(cmd=cmd, cwd=cwd, log=stdout.name))
        return _Proc(returncodes)
    monkeypatch.setattr(qlview.subprocess, 'Popen', _popen)
    return plugin


def _reduction(plugin, tmp_path, coadd2d=False):
    """Make a finished reduction row with a spec1d and spec2d on disk."""
    run_dir = tmp_path / 'DET01_175_120000'
    science = run_dir / 'b27' / 'Science'
    science.mkdir(parents=True)
    (science / 'spec1d_b27.fits').write_text('')
    (science / 'spec2d_b27.fits').write_text('')
    if coadd2d:
        coadd = run_dir / 'b27' / 'science_coadd'
        coadd.mkdir()
        (coadd / 'spec1d_b27_coadd.fits').write_text('')
        (coadd / 'spec2d_b27_coadd.fits').write_text('')
    plugin._make_reduction_row(
        run_dir.name, 'S175', '/raw/b27.fits.gz', '12:00:00', coadd2d=coadd2d,
        det_label='DET01', run_dir=str(run_dir)
    )
    return run_dir


def test_show_2d_enabled_with_spec2d(qtbot, monkeypatch, tmp_path):
    plugin = _spec2d_plugin(qtbot, monkeypatch, [])
    run_dir = _reduction(plugin, tmp_path, coadd2d=True)
    control = plugin.reduction_control_elements[run_dir.name]
    assert not control['btn_2d'].get_widget().isEnabled() \
            and not control['btn_coadd2d_2d'].get_widget().isEnabled(), \
            'The 2D buttons should be disabled until the reduction finishes'

    log_path = str(run_dir / 'DET01_175.log')
    # Phase 1 finds the spec1d and spec2d; phase 2 the coadded files
    for _ in range(2):
        plugin._check_reduction_complete(run_dir.name, str(run_dir), 'S175', log_path,
                                         coadd2d=True)
    assert control['btn_2d'].get_widget().isEnabled() \
            and control['btn_coadd2d_2d'].get_widget().isEnabled(), \
            'The 2D buttons should be enabled once their spec2d files exist'
    status = plugin.status()['reductions'][run_dir.name]
    assert status['spec2d_path'] == str(run_dir / 'b27' / 'Science' / 'spec2d_b27.fits') \
            and status['coadd_spec2d_path'] \
                == str(run_dir / 'b27' / 'science_coadd' / 'spec2d_b27_coadd.fits'), \
            'The status should report both spec2d files'


def test_show_2d_command(qtbot, monkeypatch, tmp_path):
    channels = ['QuickLook', 'Spec1D_DET01_175_120000', 'sciimg-DET01', 'resid-DET01',
                'sciimg-DET02']
    plugin = _spec2d_plugin(qtbot, monkeypatch, channels)
    run_dir = _reduction(plugin, tmp_path)
    control = plugin.reduction_control_elements[run_dir.name]
    control['spec2d_path'] = str(run_dir / 'b27' / 'Science' / 'spec2d_b27.fits')
    control['btn_2d'].set_enabled(True)

    plugin.show_spec2d_cb(None, redux_id=run_dir.name)
    assert plugin.fv.deleted == ['sciimg-DET01', 'resid-DET01'], \
            'Only the existing 2D channels of the detector should be deleted first'
    assert len(plugin.popen) == 1, 'pypeit_show_2dspec should be run once'
    cmd = plugin.popen[0]['cmd']
    assert Path(cmd[0]).name == 'pypeit_show_2dspec' \
            and cmd[1:] == [control['spec2d_path'], '--no_clear', '--det', 'DET01', '--port',
                            '12345', '--log_file', 'None'], \
            'The script should show the whole detector in this viewer, without clearing ' \
            'its channels'
    assert plugin.popen[0]['cwd'] == str(run_dir) \
            and plugin.popen[0]['log'] == str(run_dir / 'show_2dspec.log'), \
            'The script should run in the reduction directory and log there'
    assert not control['btn_2d'].get_widget().isEnabled(), \
            'The button should be disabled while the script runs'

    plugin.show_spec2d_cb(None, redux_id=run_dir.name)
    assert len(plugin.popen) == 1, 'A second press while the script runs should do nothing'


@pytest.mark.parametrize('returncodes, failed', [((None, 0), False), ((None, 1), True)])
def test_show_2d_exit(qtbot, monkeypatch, tmp_path, returncodes, failed):
    plugin = _spec2d_plugin(qtbot, monkeypatch, [], returncodes=returncodes)
    run_dir = _reduction(plugin, tmp_path)
    control = plugin.reduction_control_elements[run_dir.name]
    control['spec2d_path'] = str(run_dir / 'b27' / 'Science' / 'spec2d_b27.fits')
    plugin._set_reduction_status(run_dir.name, 'done', 'Reduced S175')

    plugin.show_spec2d_cb(None, redux_id=run_dir.name)
    timer = plugin.timers[-1]
    timer.fire()
    assert timer.delay is not None and run_dir.name in plugin._spec2d_procs, \
            'The display should be watched while the script runs'
    timer.fire()
    assert run_dir.name not in plugin._spec2d_procs, 'A finished display should be forgotten'
    assert control['btn_2d'].get_widget().isEnabled(), \
            'The button should be enabled again when the script exits'
    expected = '2D display failed' if failed else 'Reduced S175'
    assert control['label'].get_text() == expected, \
            'A failed display should be shown in the status text, and a good one not'


def test_show_2d_coadd(qtbot, monkeypatch, tmp_path):
    plugin = _spec2d_plugin(qtbot, monkeypatch, [])
    run_dir = _reduction(plugin, tmp_path, coadd2d=True)
    control = plugin.reduction_control_elements[run_dir.name]
    control['coadd_spec2d_path'] = str(run_dir / 'b27' / 'science_coadd' / 'spec2d_b27_coadd.fits')
    plugin.show_spec2d_cb(None, redux_id=run_dir.name, coadd=True)
    assert plugin.popen[0]['cmd'][1] == control['coadd_spec2d_path'] \
            and plugin.popen[0]['log'] == str(run_dir / 'show_2dspec_coadd2d.log'), \
            'Show CoAdd2D 2D should show the coadded spec2d, with its own log'
    assert f'{run_dir.name}_coadd2d' in plugin._spec2d_procs, \
            'The coadded display should be watched separately'


def test_show_2d_missing_file(qtbot, monkeypatch, tmp_path):
    plugin = _spec2d_plugin(qtbot, monkeypatch, ['sciimg-DET01'])
    run_dir = _reduction(plugin, tmp_path)
    plugin.reduction_control_elements[run_dir.name]['spec2d_path'] = str(tmp_path / 'no.fits')
    plugin.show_spec2d_cb(None, redux_id=run_dir.name)
    assert plugin.popen == [] and plugin.fv.deleted == [], \
            'Nothing should be run or deleted if the spec2d file is missing'


def test_show_2dspec_port(monkeypatch):
    from pypeit.display import display
    from pypeit.scripts.show_2dspec import Show2DSpec
    args = Show2DSpec.get_parser().parse_args(['spec2d.fits', '--port', '9123'])
    assert args.port == 9123, 'pypeit_show_2dspec should accept --port'
    assert Show2DSpec.get_parser().parse_args(['spec2d.fits']).port is None, \
            'The port should default to Ginga\'s default (None)'

    class _Stop(Exception):
        pass
    ports = []
    def _connect(port=None, **kwargs):
        ports.append(port)
        raise _Stop
    monkeypatch.setattr(display, 'connect_to_ginga', _connect)
    with pytest.raises(_Stop):
        display.show_image(np.zeros((2, 2)), port=9123)
    assert ports == [9123], 'show_image should connect to the requested port'


def test_connect_to_ginga_default_port(monkeypatch):
    from pypeit.display import display
    from ginga.util import grc

    class _Stop(Exception):
        pass
    ports = []
    def _client(host, port):
        ports.append(port)
        raise _Stop
    monkeypatch.setattr(display.grc, 'RemoteClient', _client)
    monkeypatch.setattr(grc, 'default_rc_port', 9555)
    for port in [None, 9123]:
        with pytest.raises(_Stop):
            display.connect_to_ginga(port=port)
    assert ports == [9555, 9123], \
            'connect_to_ginga should use Ginga\'s default port, read when called, if no ' \
            'port is given'
