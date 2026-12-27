"""
Tests for the PypeIt ginga view plugins, without a running viewer.
"""
import argparse

import numpy as np
import pytest

from pypeit.display.viewer import state
from pypeit.display.viewer.panel import FileView, slit_zoom
from pypeit.display.views.calib import CalibView
from pypeit.display.views.edges import EdgesView
from pypeit.display.views.flats import FlatsView
from pypeit.display.views.spec2d import Spec2dView
from pypeit.display.views.tilts import TiltsView


class FakeWidget:
    def __init__(self, index=0, state=False):
        self.index = index
        self.state = state

    def get_index(self):
        return self.index

    def get_state(self):
        return self.state


def _plugin(cls, args, options=None):
    # Bypass the ginga plugin constructor, which needs a running viewer
    plugin = object.__new__(cls)
    plugin.state = state.ViewState('cmd', args, '/a/file.fits')
    plugin.state.options = {} if options is None else options
    plugin.w = {}
    return plugin


def _spec2d_args(**kwargs):
    args = dict(
        det=None, channels=None, showmask=None, show_wave_rms=False, ignore_extract_mask=False
    )
    args.update(kwargs)
    return argparse.Namespace(**args)


def _channel_boxes(states, mask):
    boxes = {i: FakeWidget(state=s) for i, s in enumerate(states)}
    boxes['mask'] = FakeWidget(state=mask)
    return boxes


def test_spec2d_options():
    plugin = _plugin(
        Spec2dView, _spec2d_args(), options=dict(detname='DET01', detectors=['DET01', 'MSC02'])
    )
    plugin.w['det'] = FakeWidget(index=1)
    plugin.w['channels'] = _channel_boxes((True, False, False, True), True)
    plugin.w['show_wave_rms'] = FakeWidget(state=True)
    plugin.w['ignore_extract_mask'] = FakeWidget(state=False)
    args = plugin.options_args(_spec2d_args())
    assert args.det == 'MSC02', 'The selected detector should be used'
    assert args.channels == '0,3', 'Only the checked channels should be shown'
    assert args.showmask == [], 'Checking the mask channel should show the mask bits'
    assert args.show_wave_rms is True, 'The wavelength RMS option should be set'

    plugin.w['channels'] = _channel_boxes((True,)*4, False)
    args = plugin.options_args(_spec2d_args(showmask=['BPM']))
    assert args.channels is None, 'All channels checked should give the default'
    assert args.showmask is None, 'Unchecking the mask channel should remove it'

    plugin.w['channels'] = _channel_boxes((True,)*4, True)
    args = plugin.options_args(_spec2d_args(showmask=['BPM']))
    assert args.showmask == ['BPM'], 'The mask flags given on the command line should be kept'


def test_flats_options():
    plugin = _plugin(FlatsView, argparse.Namespace(type='all'))
    plugin.w['type'] = FakeWidget(index=2)
    assert plugin.options_args(argparse.Namespace(type='all')).type == 'illum', \
        'The selected flat type should be used'


def test_calib_options():
    args = argparse.Namespace(det=None, ivar=False, mask=False, slits=False)
    plugin = _plugin(
        CalibView, args, options=dict(detname='DET01', detectors=['DET01', 'DET02'])
    )
    for key in ['ivar', 'mask', 'slits']:
        plugin.w[key] = FakeWidget(state=key == 'ivar')
    plugin.w['det'] = FakeWidget(index=1)
    new = plugin.options_args(argparse.Namespace(**vars(args)))
    assert new.det == 'DET02', 'The selected detector should be used'
    assert new.ivar is True and new.mask is False, 'The checked channels should be used'
    del plugin.w['det']
    new.det = 'DET02'
    assert plugin.options_args(new).det is None, \
        'Without a detector menu, no detector should be requested'


def test_slit_zoom():
    window = (900, 600)
    scale = slit_zoom(60., window, (False, False, False), 0.)
    assert np.isclose(scale, 900 / 180.), \
        'Without rotation, the slit should fill a third of the window width'
    scale = slit_zoom(60., window, (False, False, True), 0.)
    assert np.isclose(scale, 600 / 180.), \
        'With the axes swapped, the slit should fill a third of the window height'
    scale = slit_zoom(60., window, (True, True, False), 90.)
    assert np.isclose(scale, 600 / 180.), \
        'Rotated by 90 deg, the slit should fill a third of the window height'
    scale = slit_zoom(1., window, (False, False, False), 0.)
    assert scale == 8., 'The zoom should be limited for narrow slits'


class FakeShell:
    def show_help_text(self, name, text):
        self.name = name
        self.text = text


@pytest.mark.parametrize('cls', [Spec2dView, EdgesView, FlatsView, CalibView, TiltsView, FileView])
def test_help_is_unique_rst(cls):
    plugin = object.__new__(cls)
    plugin.fv = FakeShell()
    plugin.help()
    assert plugin.fv.name == cls.__name__, 'The help tab should be named after the plugin'
    assert plugin.fv.text.startswith(f'{cls.__name__}\n{"=" * len(cls.__name__)}\n'), \
        'The help should start with the plugin name as its title'
    assert cls.__doc__.split('\n')[1].strip() in plugin.fv.text, \
        'The help should include the docstring of the plugin class'
    assert 'Control panel' in plugin.fv.text and '.. include' not in plugin.fv.text, \
        'The help should end with the shared panel description, without Sphinx directives'


class FakeEntry:
    def __init__(self, text):
        self.text = text

    def get_text(self):
        return self.text


class FakeErrors:
    def show_error(self, text):
        self.error = text


def test_current_args(tmp_path):
    shown = tmp_path / 'Edges_A_0_DET01.fits.gz'
    other = tmp_path / 'Edges_B_0_DET01.fits.gz'
    shown.touch()
    other.touch()
    plugin = _plugin(EdgesView, argparse.Namespace(trace_file=str(shown), try_old=False))
    plugin.state.path = str(shown)
    plugin.fv = FakeErrors()
    plugin.w['file'] = FakeEntry(str(shown))
    assert plugin.current_args().trace_file == str(shown), \
        'Without a new path, the file shown should be displayed again'
    plugin.w['file'] = FakeEntry(other.name)
    assert plugin.current_args().trace_file == str(other.resolve()), \
        'A relative path should be relative to the directory of the file shown'
    assert plugin.state.args.trace_file == str(shown), \
        'The arguments of the display should not be changed'
    plugin.w['file'] = FakeEntry('missing.fits')
    assert plugin.current_args() is None and 'missing.fits' in plugin.fv.error, \
        'A file that does not exist should be reported and not displayed'
