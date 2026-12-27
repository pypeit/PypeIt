"""
Module to run tests on the ginga display tools
"""
import argparse
import logging
import socket
import subprocess
import sys
import threading
import time

from IPython import embed

import numpy as np
import pytest

from astropy.io import fits
from astropy.table import Table

from qtpy import QtCore
from qtpy import QtWidgets
from qtpy.QtTest import QTest

from pypeit import __version__
from pypeit import alignframe
from pypeit import extraction
from pypeit import find_objects
from pypeit.core import datacube
from pypeit.display import plugins_available
from pypeit.display import display
from pypeit.display import remote
from pypeit.display.pypeit_modes import Spec1DMode, key_bindings_text
from pypeit.display.viewer import app
from pypeit.display.viewer import debug
from pypeit.display.viewer import jobs
from pypeit.display.viewer import slits
from pypeit.display.viewer import state
from pypeit.display.viewer.overlays import LegendOverlay, MarkerOverlay, TraceOverlay
from pypeit.display.views import calib
from pypeit.display.views import spec2d
from pypeit.display.views.spec1d import spec1d_channel_name
from pypeit.display.views.spec2d import wave_rms_image
from pypeit.images import pypeitimage
from pypeit.scripts.chk_alignments import ChkAlignments
from pypeit.onespec import OneSpec, is_onespec_file
from pypeit.scripts.show_1dspec import Show1DSpec
from pypeit.slittrace import SlitTraceSet
from pypeit.spectrographs.util import load_spectrograph


def test_plugin():
    success, report = plugins_available(return_report=True)
    assert success, report


class MockViewer:
    """Minimal stand-in for a ginga viewer used to test the overlays."""
    def __init__(self, datarect, scale=1.0):
        self.datarect = datarect
        self.scale = scale

    def get_datarect(self):
        return self.datarect

    def get_scale_xy(self):
        return (self.scale, self.scale)

    def get_window_size(self):
        return (800, 600)


def _traces(ntrace, nspec=4096, spacing=10.):
    y = np.arange(nspec)
    return np.column_stack([20 + spacing*i + 2*np.sin(y/500) for i in range(ntrace)])


def test_trace_overlay_culls_and_decimates():
    trc = _traces(20)
    overlay = TraceOverlay(trc, labels=[f'T{i}' for i in range(20)], max_vertices=50)
    # View a region including only some of the traces, and part of the rows
    objs = overlay.build(MockViewer((0., 1000., 75., 2000.), scale=2.))
    paths = [o for o in objs if o.kind == 'path']
    texts = [o for o in objs if o.kind == 'text']
    # Traces at 20, 30, ..., 80 (plus the margin) are in view
    assert 5 <= len(paths) < 20, 'Only the traces in view should be drawn'
    assert len(texts) == len(paths), 'Each trace drawn should have its label'
    # The number of vertices is limited
    assert all(len(p.points) <= 52 for p in paths), 'The number of vertices should be limited'
    # Only the rows near the view are drawn
    assert all(np.min(np.asarray(p.points)[:, 1]) > 900 for p in paths), \
        'Only the rows near the view should be drawn'


def test_trace_overlay_level_of_detail():
    trc = _traces(300, spacing=7.)
    vwr = MockViewer((0., 0., 2200., 4096.), scale=0.2)
    overlay = TraceOverlay(trc, labels=[f'F{i}' for i in range(300)], fontsize=12., owner=vwr)
    # Zoomed out: only the note is drawn
    objs = overlay.build(vwr)
    assert len(objs) == 1 and objs[0].kind == 'text' and '300' in objs[0].text, \
        'Zoomed out, only the note to zoom in should be drawn'
    # ... and nothing in other viewers (e.g., the Pan plugin)
    assert len(overlay.build(MockViewer((0., 0., 2200., 4096.), scale=0.2))) == 0, \
        'The note should not be drawn in other viewers'
    # Zoomed in, but traces too close for labels
    vwr.datarect, vwr.scale = (500., 1000., 700., 1200.), 1.5
    objs = overlay.build(vwr)
    assert len(objs) > 0 and all(o.kind == 'path' for o in objs), \
        'Traces that are too close should be drawn without labels'
    # Zoomed in enough to show labels
    vwr.datarect, vwr.scale = (500., 1000., 600., 1100.), 4.
    objs = overlay.build(vwr)
    assert any(o.kind == 'text' for o in objs), \
        'The labels should be drawn when there is room for them'


def test_trace_overlay_declutter():
    # Traces 5 pixels apart; at a scale of 2, labels (fontsize 12) need
    # ~14.4 screen pixels, so only every other label is drawn
    trc = _traces(20, spacing=5.)
    vwr = MockViewer((0., 0., 200., 4096.), scale=2.)
    overlay = TraceOverlay(trc, labels=[f'T{i}' for i in range(20)], fontsize=12., owner=vwr)
    texts = [o for o in overlay.build(vwr) if o.kind == 'text']
    assert 5 <= len(texts) <= 10, \
        'Only some of the labels should be drawn if there is no room for all'
    x = np.sort([t.x for t in texts])
    assert np.all(np.diff(x) * 2. >= 14.4), 'The labels should not overlap'
    # No labels in other viewers
    other = MockViewer((0., 0., 200., 4096.), scale=2.)
    assert not any(o.kind == 'text' for o in overlay.build(other)), \
        'The labels should not be drawn in other viewers'


def test_trace_overlay_nearest():
    trc = _traces(10)
    overlay = TraceOverlay(trc, labels=[f'T{i}' for i in range(10)])
    vwr = MockViewer((0., 0., 200., 4096.), scale=1.)
    assert overlay.nearest(vwr, trc[1000, 3] + 1., 1000.) == 3, \
        'The trace under the cursor should be found'
    assert overlay.nearest(vwr, 1000., 1000.) is None, \
        'No trace should be found far from all of them'
    assert overlay.nearest(vwr, trc[0, 3], -100.) is None, \
        'No trace should be found outside the spectral range'
    # The hovered trace is highlighted and labeled
    overlay.hover = 3
    objs = overlay.build(vwr)
    assert any(o.kind == 'path' and o.color == 'cyan' for o in objs), \
        'The trace under the cursor should be highlighted'
    assert any(o.kind == 'text' and o.text == 'T3' and o.color == 'cyan' for o in objs), \
        'The trace under the cursor should be labeled'


def test_marker_overlay():
    rng = np.random.default_rng(seed=42)
    x, y = rng.uniform(0, 1000, size=(2, 20000))
    overlay = MarkerOverlay(x, y, max_markers=1000)
    # Only markers in view are selected, at most max_markers
    indx = overlay.select(MockViewer((0., 0., 500., 500.), scale=4.))
    assert 0 < indx.size <= 1000, 'The number of markers should be limited'
    assert np.all(x[indx] <= 500) and np.all(y[indx] <= 500), \
        'Only the markers in view should be drawn'
    # Zoomed out, at most one marker per screen patch (3 pixels) is selected
    indx = overlay.select(MockViewer((0., 0., 1000., 1000.), scale=0.1))
    assert indx.size <= (1000 * 0.1 / 3 + 1)**2, \
        'Zoomed out, there should be at most one marker per screen patch'
    cells = np.floor(np.column_stack([x[indx], y[indx]]) * 0.1 / 3).astype(int)
    assert len(np.unique(cells, axis=0)) == indx.size, \
        'No two markers should be in the same screen patch'


def test_parse_detname(tmp_path):
    ofile = tmp_path / 'spec2d_test.fits'
    hdr = fits.Header()
    hdr['HIERARCH ALLSPEC2D_DETS'] = 'DET03,MSC01'
    fits.HDUList([fits.PrimaryHDU(header=hdr)]).writeto(ofile)
    assert spec2d.get_detnames(ofile) == ['DET03', 'MSC01'], \
        'The detectors should be read from the header'
    assert spec2d.parse_detname(ofile) == 'DET03', 'The first detector should be the default'
    assert spec2d.parse_detname(ofile, det=2) == 'DET02', 'A detector number should give its name'
    assert spec2d.parse_detname(ofile, det='2') == 'DET02', 'A detector number can be a string'
    assert spec2d.parse_detname(ofile, det='MSC01') == 'MSC01', 'A detector name should not change'


def test_cuts():
    rng = np.random.default_rng(seed=42)
    img = rng.normal(size=(200, 200))
    gpm = np.ones(img.shape, dtype=bool)
    lo, hi = spec2d._cuts(img, gpm)
    assert -1.5 < lo < -0.5 and 3.5 < hi < 4.5, \
        'The cuts should be -1 and 4 standard deviations from the mean'
    assert spec2d._cuts(img, np.zeros(img.shape, dtype=bool)) is None, \
        'There should be no cuts without good pixels'


def test_spec1d_channel_name(tmp_path):
    ofile = tmp_path / 'spec1d_b27.fits'
    # New file
    assert spec1d_channel_name(ofile, {'Image': None}) == 'spec1d_b27', \
        'The channel should have the name of the file'
    # File already shown
    channels = {'spec1d_b27': str(ofile)}
    assert spec1d_channel_name(ofile, channels) == 'spec1d_b27', \
        'A file already shown should use its channel'
    # File with the same name in another directory, or channel with the same
    # name that does not show a spectrum
    other = tmp_path / 'other' / 'spec1d_b27.fits'
    assert spec1d_channel_name(other, channels) == 'spec1d_b27 (2)', \
        'A different file with the same name should use a new channel'
    assert spec1d_channel_name(ofile, {'spec1d_b27': None}) == 'spec1d_b27 (2)', \
        'A channel that does not show a spectrum should not be reused'
    channels['spec1d_b27 (2)'] = str(other)
    assert spec1d_channel_name(other, channels) == 'spec1d_b27 (2)', \
        'The other file should use its channel once it is shown'


def test_show_1dspec_parser():
    args = Show1DSpec.parse_args(options=['spec1d.fits'])
    assert args.clear and args.chname is None, 'By default, the viewer should be cleared'
    args = Show1DSpec.parse_args(options=['spec1d.fits', '--no_clear', '--chname', 'test'])
    assert not args.clear and args.chname == 'test', 'The options should be parsed'


def test_spec2d_make_channel():
    rng = np.random.default_rng(seed=42)
    shape = (100, 50)
    sciimg = rng.normal(size=shape) + 10.
    gpm = np.ones(shape, dtype=bool)
    data = spec2d.Spec2DDisplay(
        file=None, detname='DET01', detnames=['DET01'], prefix='A_', removetrace=True,
        sciimg=sciimg, skymodel=np.full(shape, 10.), objmodel=None, ivarmodel=np.ones(shape),
        img_gpm=gpm, model_gpm=gpm, bpmmask=np.zeros(shape, dtype=np.int16)
    )
    chan = data.make_channel(0)
    assert chan.name == 'A_sciimg-DET01' and chan.show_traces and chan.key == 0, \
        'The first channel should be the science image, with the traces'
    chan = data.make_channel(1)
    assert chan.name == 'A_skysub-DET01' and not chan.show_traces, \
        'The traces should not be shown in the sky-subtracted image with removetrace'
    assert np.allclose(chan.image, sciimg - 10.), 'The sky should be subtracted'
    assert data.make_channel(2).cuts == (-5.0, 5.0), \
        'The residuals should be shown between -5 and 5 sigma'
    # No object model, so no residual image
    assert data.make_channel(3) is None, \
        'There should be no residual image without an object model'
    chan = data.make_channel('mask')
    assert chan.name == 'A_MASK' and not chan.show_slits, \
        'The mask should be shown without the slits'


def test_ginga_home(monkeypatch, tmp_path):
    monkeypatch.setattr(app.Path, 'home', lambda: tmp_path)
    assert app.get_ginga_home() == tmp_path / '.pypeit' / 'ginga', \
        'The ginga preferences should be with the other PypeIt settings of the user'


def test_display_does_not_import_viewer():
    # The reduction code imports pypeit.display.display, which must work without
    # ginga's GUI modules (e.g., on a remote machine)
    code = (
        'import sys; from pypeit.display import display, remote; '
        'print([m for m in sys.modules if m.startswith(("ginga.gw", "ginga.canvas", "qtpy", '
        '"pypeit.display.viewer", "pypeit.display.views"))])'
    )
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0 and result.stdout.strip() == '[]', \
        f'The viewer and the GUI modules should not be imported: {result.stdout}'


def test_viewer_headless():
    # Smoke test of the in-process viewer.  Under pytest (and without a
    # display), show() must not wait for the window to be closed.
    rng = np.random.default_rng(seed=42)
    img = rng.normal(size=(200, 100))
    waveimg = np.tile(np.linspace(4000., 5000., num=200)[:, None], (1, 100))
    left = np.column_stack([np.full(200, 10.), np.full(200, 50.)])
    right = left + 30.
    pv = app.get_viewer()
    vwr, ch = display.show_image(img, chname='test', waveimg=waveimg, cuts=(-1., 1.), clear=True)
    assert vwr is pv, 'The viewer of this process should be used when it exists'
    display.show_slits(vwr, ch, left, right, slit_ids=np.array([1, 2]))
    display.show_trace(vwr, ch, left + 15., trc_name=np.array(['obj1', 'obj2']))
    vwr2, ch2 = display.show_image(img, chname='test2', wcs_match=True)
    assert vwr2 is vwr, 'The same viewer should be used for all the images'
    t = time.perf_counter()
    display.show()
    assert time.perf_counter() - t < 30., 'The viewer should not wait for the user under pytest'
    assert {'test', 'test2'} <= set(vwr.channel_names()), 'Both images should be shown'
    # Left edges, right edges, slit IDs, and traces
    assert len(ch.fitsimage.get_canvas().get_tags_by_tag_pfx(display.TAG_PREFIX)) == 4, \
        'The left and right edges, slit IDs, and traces should be drawn'
    # The channels are linked
    ch.fitsimage.set_pan(20., 100.)
    assert np.allclose(ch2.fitsimage.get_pan()[:2], (20., 100.)), 'The channels should be linked'
    # The labels of the running local plugins do not widen the window
    optray = vwr.shell.gpmon.get_plugin('Operations').w.optray.get_widget()
    assert optray.sizePolicy().horizontalPolicy() == QtWidgets.QSizePolicy.Policy.Ignored, \
        'The labels of the local plugins should not widen the window'


def test_continue_button():
    pv = app.get_viewer()
    assert pv._continue_btn is not None, 'The viewer should have a Continue button'
    pv.set_waiting(['check the sky'])
    assert pv._continue_btn.get_widget().isEnabled(), \
        'The Continue button should be enabled while a display waits for the user'
    assert 'check the sky' in pv.shell.w.root.get_widget().windowTitle(), \
        'The window title should say what the user is asked to check'
    pv.set_waiting([])
    assert not pv._continue_btn.get_widget().isEnabled(), \
        'The Continue button should be disabled when nothing waits'


def test_linked_groups():
    pv = app.get_viewer()
    img = np.zeros((100, 50))
    for name in ['a1', 'a2', 'b1', 'b2']:
        display.show_image(img, chname=name, viewer=pv)
    pv.set_wcs_match('a1', chnames=['a1', 'a2'])
    pv.set_wcs_match('b1', chnames=['b1', 'b2'])
    pv.channel('a1').fitsimage.set_pan(10., 20.)
    pv.channel('b1').fitsimage.set_pan(30., 40.)
    assert np.allclose(pv.channel('a2').fitsimage.get_pan()[:2], (10., 20.)), \
        'Channels linked together should pan together'
    assert np.allclose(pv.channel('b2').fitsimage.get_pan()[:2], (30., 40.)), \
        'Channels of another display should not follow the first display'


def _tilt_table():
    return Table(
        {
            'goodpix_spat': [np.array([10., 11.])], 'goodpix_tilt': [np.array([5., 6.])],
            'good2dfit_lid': [np.array([0, 0, 1, 1])],
            'good2dfit_spat': [np.array([1., 2., 3., 4.])],
            'good2dfit_tilt': [np.array([1., 1., 2., 2.])]
        }
    )


def test_record_and_replay(tmp_path):
    rng = np.random.default_rng(seed=42)
    img = rng.normal(size=(100, 60))
    left = np.column_stack([np.full(100, 5.), np.full(100, 35.)])
    rec = display.RecordingViewer()
    vwr, ch = display.show_image(img, chname='rec1', cuts=(-1, 1), clear=True, viewer=rec)
    assert vwr is rec and isinstance(ch, display.RecordedChannel), \
        'Without a viewer, show_image should only record the display'
    display.show_slits(
        vwr, ch, left, left + 20., slit_ids=np.array([1, 2]),
        maskdef_ids=np.array([None, 4], dtype=object)
    )
    display.show_trace(vwr, ch, left + 10., trc_name=np.array(['obj1', 'obj2']))
    display.show_points(vwr, ch, [10, 20], [15, 25], legend='pts')
    display.show_legend(vwr, ch, ['one', 'two'], ['red', 'cyan'])
    display.show_tilts(vwr, ch, _tilt_table())
    vwr2, ch2 = display.show_image(img, chname='rec2', wcs_match=True, viewer=rec)
    assert len(rec.ops) == 7, 'Each display call should be recorded'

    manifest = display.write_recorded(rec.ops, tmp_path)
    pv = app.get_viewer()
    chnames = debug.replay_recorded(pv, manifest)
    assert chnames == ['rec1', 'rec2'], 'The recorded channels should be shown'
    canvas = pv.channel('rec1').fitsimage.get_canvas()
    # Left edges, right edges, slit IDs, mask IDs, traces, points, legend,
    # and the tilt markers, lines, and legend
    assert len(canvas.get_tags_by_tag_pfx(display.TAG_PREFIX)) == 10, \
        'All recorded overlays should be drawn'
    assert np.allclose(pv.channel('rec1').fitsimage.get_image().get_data(), img), \
        'The recorded image should be shown'


def _legends(ch):
    """Return the legends drawn on a channel."""
    canvas = ch.fitsimage.get_canvas()
    objs = [canvas.get_object_by_tag(t) for t in canvas.get_tags_by_tag_pfx(display.TAG_PREFIX)]
    return [obj for obj in objs if isinstance(obj, LegendOverlay)]


def _legend_position(ch):
    """Return the window position of the labels, as they are drawn."""
    legend = _legends(ch)[0]
    legend.draw(ch.fitsimage)
    _, text = legend._cache[id(ch.fitsimage)]
    return [t.get_cpoints(ch.fitsimage)[0].tolist() for t in text]


def test_show_legend():
    pv = app.get_viewer()
    vwr, ch = display.show_image(np.zeros((200, 100)), chname='legend', viewer=pv)
    display.show_legend(vwr, ch, ['first', 'second'], ['red', 'cyan'])
    assert _legends(ch)[0].labels == ['first', 'second'], 'The legend should have the labels'
    assert _legends(ch)[0].colors == ['red', 'cyan'], 'The legend should have the colors'
    corner = _legend_position(ch)
    assert np.allclose(corner, [[10, 20], [10, 40]], atol=1), \
        'The legend should be in the top-left corner'
    ch.fitsimage.set_pan(10., 20.)
    ch.fitsimage.scale_to(8., 8.)
    assert np.allclose(_legend_position(ch), corner, atol=1), \
        'The legend should not move when the image is panned and zoomed'
    with pytest.raises(ValueError):
        # One color for two labels
        display.show_legend(vwr, ch, ['first', 'second'], ['red'])

    display.show_tilts(vwr, ch, _tilt_table(), tagpfx='pypeit_tilts')
    canvas = ch.fitsimage.get_canvas()
    assert any(
        isinstance(canvas.get_object_by_tag(t), LegendOverlay)
        for t in canvas.get_tags_by_tag_pfx('pypeit_tilts')
    ), 'The legend of the tilts should be removed together with the tilts'


def test_show_trace_single_name():
    pv = app.get_viewer()
    vwr, ch = display.show_image(np.zeros((200, 100)), chname='single', viewer=pv)
    display.show_trace(vwr, ch, np.full(200, 50.), 'SPAT0050-SLIT0050-DET01')
    canvas = ch.fitsimage.get_canvas()
    trace = canvas.get_object_by_tag(canvas.get_tags_by_tag_pfx(display.TAG_PREFIX)[0])
    assert trace.labels == ['SPAT0050-SLIT0050-DET01'], \
        'The name of a single trace can be given as a string'


def test_whitelight_legend():
    pv = app.get_viewer()
    rng = np.random.default_rng(seed=42)
    img = rng.normal(size=(40, 30))
    datacube.whitelight_objfind_qa(
        img, np.ones_like(img), np.ones(img.shape, dtype=bool), img, (10., 20.), (11., 21.),
        manual_position=(12., 22.)
    )
    for chname in ['Whitelight', 'Whitelight S/N', 'Gaussian Model']:
        legend = _legends(pv.channel(chname))[0]
        assert list(zip(legend.labels, legend.colors)) == [
            ('Gaussian: x=10.00, y=20.00', 'red'), ('DAOStarFinder: x=11.00, y=21.00', 'green'),
            ('Manual: x=12.00, y=22.00', 'orange')
        ], 'The legend should have the position found by each method'


def _shown_slit_ids(rec):
    """Return the slit IDs of each recorded call that shows slits."""
    return [kwargs['slit_ids'] for func, _, kwargs in rec.ops if func == 'show_slits']


@pytest.mark.parametrize('pypeline', ['MultiSlit', 'Echelle'])
def test_debug_displays_slit_ids(pypeline, monkeypatch):
    left = np.tile([10., 40.], (100, 1))
    slit_set = SlitTraceSet(
        left, left + 20., pypeline, nspat=70, PYP_SPEC='dummy',
        ech_order=np.array([51, 50]) if pypeline == 'Echelle' else None
    )
    ids = [51, 50] if pypeline == 'Echelle' else [20, 50]
    img = np.zeros((100, 70))
    sci = pypeitimage.PypeItImage(img, ivar=np.ones_like(img))

    # Record the displays, instead of drawing them in the viewer of this process
    rec = display.RecordingViewer()
    monkeypatch.setattr(display, 'current_viewer', lambda: rec)
    for cls in [extraction.Extract, find_objects.FindObjects]:
        # Bypass the constructor, which needs a full reduction
        obj = object.__new__(cls)
        obj.spectrograph = load_spectrograph('shane_kast_blue')
        obj.det = 1
        obj.sciImg = sci
        obj.slits = slit_set
        obj.slits_left, obj.slits_right, _ = slit_set.select_edges()
        obj.show('image', image=img, slits=True, block=False)
        assert np.array_equal(_shown_slit_ids(rec)[-1], ids), \
            f'{cls.__name__} should label the slits with their IDs or orders'
    assert len(_shown_slit_ids(rec)) == 2, 'Both displays should show the slits'

    monkeypatch.setattr(display, 'show', lambda: None)
    alignframe.show_alignment(img, slits=slit_set)
    assert np.array_equal(_shown_slit_ids(rec)[-1], ids), \
        'The alignments should label the slits with their IDs or orders'


def test_viewer_round_trip(tmp_path):
    # Serve requests from the viewer of this process, as pypeit_ginga does
    pv = app.get_viewer()
    plugin = pv.get_global_plugin('PypeItRemote')
    plugin.jobs.waiting_callback = pv.set_waiting
    sock = socket.socket()
    sock.bind(('127.0.0.1', 0))
    sock.listen(4)
    port = sock.getsockname()[1]
    plugin.serve(sock)
    try:
        assert remote.ping(port=port)['version'] == __version__, \
            'The viewer should answer requests'

        rec = display.RecordingViewer()
        vwr, ch = display.show_image(np.ones((40, 30)), chname='sent', clear=True, viewer=rec)
        display.show_slits(vwr, ch, np.full(40, 5.), np.full(40, 20.))
        manifest = display.write_recorded(rec.ops, tmp_path)

        # The client blocks while the viewer works, so it runs on a thread,
        # and the GUI events are processed here.
        result = {}
        thread = threading.Thread(
            target=lambda: result.update(
                status=remote.send_command(
                    'debug', dict(manifest=str(manifest), message='check', wait=True),
                    replace=False, timeout=60., poll_interval=0.02, port=port, start=False
                )
            )
        )
        thread.start()
        for i in range(1000):
            pv._update(duration=0.01)
            if len(plugin.jobs.waiting_jobs()) > 0:
                break
        # The viewer is told about the waiting display through the GUI queue
        pv._update(duration=0.05)
        assert 'sent' in pv.channel_names(), 'The display sent to the viewer should be shown'
        assert thread.is_alive(), 'The client should wait for the user to press Continue'
        assert pv._continue_btn.get_widget().isEnabled(), \
            'The Continue button should be enabled while the client waits'
        pv.continue_()
        while thread.is_alive():
            pv._update(duration=0.01)
        assert result['status']['state'] == 'done', \
            'The client should continue after the user presses Continue'
    finally:
        plugin.stop_serving()
        plugin._thread = None


def _record_display(monkeypatch, tmp_path, port, wait):
    """
    Record a display to be sent with ``display._send_recorded`` to the given
    port, with the temporary files written in ``tmp_path``.
    """
    # Displays are not sent while running under pytest
    monkeypatch.delenv('PYTEST_CURRENT_TEST')
    monkeypatch.setattr(remote, 'get_ports', lambda: [port])
    monkeypatch.setattr(display, 'wait_for_user', lambda platform=None: wait)
    monkeypatch.setattr(display.tempfile, 'tempdir', str(tmp_path))
    rec = display.RecordingViewer()
    display.show_image(np.ones((40, 30)), chname='tmpfiles', clear=True, viewer=rec)
    return rec


def test_no_files_without_viewer(tmp_path, monkeypatch):
    # Get a port that nobody is listening on
    with socket.socket() as sock:
        sock.bind(('127.0.0.1', 0))
        port = sock.getsockname()[1]
    rec = _record_display(monkeypatch, tmp_path, port, False)
    written = []
    monkeypatch.setattr(display, 'write_recorded', lambda *args: written.append(args))
    display._send_recorded(rec)
    assert len(written) == 0, 'No files should be written if there is no viewer'
    assert not rec.pending, 'The displays that cannot be shown should be dropped'


def test_files_deleted_while_waiting(tmp_path, monkeypatch):
    pv = app.get_viewer()
    plugin = pv.get_global_plugin('PypeItRemote')
    plugin.jobs.waiting_callback = pv.set_waiting
    sock = socket.socket()
    sock.bind(('127.0.0.1', 0))
    sock.listen(4)
    rec = _record_display(monkeypatch, tmp_path, sock.getsockname()[1], True)
    # Record the files when they are written.  On a slow computer, they can be
    # deleted before the loop below looks for them.
    written = []
    write_recorded = display.write_recorded

    def _write_recorded(ops, directory):
        manifest = write_recorded(ops, directory)
        written.extend(tmp_path.rglob('*.*'))
        return manifest

    monkeypatch.setattr(display, 'write_recorded', _write_recorded)
    plugin.serve(sock)
    try:
        thread = threading.Thread(target=display._send_recorded, args=(rec,), daemon=True)
        thread.start()
        for i in range(1000):
            pv._update(duration=0.01)
            nfiles = len(list(tmp_path.iterdir()))
            if len(plugin.jobs.waiting_jobs()) > 0 and nfiles == 0:
                break
        assert len(written) > 0, 'The display should be sent through temporary files'
        assert nfiles == 0, 'The files should be deleted once the viewer has read them'
        assert thread.is_alive(), 'The client should still wait for the user'
        assert 'tmpfiles' in pv.channel_names(), 'The display should be shown'
        pv.continue_()
        for i in range(1000):
            pv._update(duration=0.01)
            if not thread.is_alive():
                break
        assert not thread.is_alive(), \
            'The client should continue after the user presses Continue'
    finally:
        plugin.stop_serving()
        plugin._thread = None


def test_is_onespec_file(tmp_path):
    wave = np.linspace(4000., 5000., num=100)
    spec = OneSpec(
        wave, wave, np.ones_like(wave), PYP_SPEC='shane_kast_blue', ivar=np.ones_like(wave),
        mask=np.ones(wave.size, dtype=int), ext_mode='OPT', fluxed=False
    )
    ofile = tmp_path / 'onespec.fits'
    spec.to_file(str(ofile), overwrite=True)
    assert is_onespec_file(ofile), 'A OneSpec file should be identified'
    # A file that is not a OneSpec file
    other = tmp_path / 'other.fits'
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.zeros((2, 2)))]).writeto(other)
    assert not is_onespec_file(other), 'Other files should not be identified as OneSpec files'


def test_spec1d_key_bindings_documented():
    # The bindings of the spec1d mode must be listed in the text shown by the
    # "Keys" button of Spec1dView (the docstring of Spec1DMode)

    class _Viewer:
        def get_logger(self):
            return logging.getLogger('test')

    actions = Spec1DMode(_Viewer(), settings={}).actions
    text = key_bindings_text()
    for action, key, description in [
        ('kp_help', 'h', '* h :'), ('kp_smooth_more', 's', '* s :'),
        ('kp_smooth_less', 'a', '* a :'), ('kp_no_smooth', 'A', '* A (shift + a) :'),
        ('kp_cut_x_range', 'singlequote', '* singlequote :'), ('kp_fitting', 'f', '* f :'),
        ('kp_clear_marks', 'c', '* c :'), ('kp_next_spec', 'n', '* n :'),
        ('kp_prev_spec', 'p', '* p :')
    ]:
        assert f'spec1d+{key}' in actions[action], f'{key} should be bound to {action}'
        assert description in text, f'The help should describe the {key} key'


def test_wave_rms_image():
    # Three 10-pixel wide slits separated by 10-pixel gaps
    nspec, nspat = 50, 70
    left = np.tile(np.array([10., 30., 50.]), (nspec, 1))
    slits = SlitTraceSet(left_init=left, right_init=left + 10., pypeline='MultiSlit',
                         nspat=nspat, PYP_SPEC='dummy')

    # No diagnostics table means no RMS image
    assert wave_rms_image(slits, None) is None, 'Should not build an image without a table'

    # Table rows are matched by ID, not order; the last slit has no solution
    wavesol = Table()
    wavesol['SpatOrderID'] = slits.spat_id[[1, 0]]
    wavesol['RMS'] = [0.2, 0.1]
    rms_img = wave_rms_image(slits, wavesol)

    assert rms_img.shape == (nspec, nspat), 'Bad image shape'
    spec = nspec // 2
    assert rms_img[spec, 15] == 0.1, 'Bad RMS for the first slit'
    assert rms_img[spec, 35] == 0.2, 'Bad RMS for the second slit'
    assert rms_img[spec, 55] == 0., 'Slit without a solution should be 0'
    assert rms_img[spec, 25] == 0., 'Pixels between slits should be 0'

    # Masked slits are not included
    slits.mask[0] = slits.bitmask.turn_on(slits.mask[0], 'BADWVCALIB')
    assert wave_rms_image(slits, wavesol)[spec, 15] == 0., 'Masked slit should be 0'

    # The image follows the slits when they are shifted for flexure
    assert wave_rms_image(slits, wavesol, flexure=5.)[spec, 43] == 0.2, 'Bad flexure shift'


def test_slit_table_selection():
    pv = app.get_viewer()
    # The plugin modules need the viewer (and its GUI toolkit) to exist
    display.show_image(np.zeros((200, 600)), chname='slit_table', viewer=pv)
    ch = pv.channel('slit_table')
    fi = ch.fitsimage
    # Slits of different widths: 100 pixels centered at 100, 20 at 310
    left = np.column_stack([np.full(200, 50.), np.full(200, 300.)])
    right = left + np.array([100., 20.])
    view_state = state.ViewState('view_fits', argparse.Namespace(), '/a/file.fits')
    view_state.chnames = ['slit_table']
    view_state.slits = slits.SlitTable(left, right, slit_ids=[200, 1000])
    # Start the plugin as a display does
    state.finish_display(pv.shell, view_state, plugin_name='FileView', link=False)
    pv._update(duration=0.05)
    plugin = ch.opmon.get_plugin('FileView')
    tv = plugin.w['slits'].get_widget()
    assert [tv.topLevelItem(i).text(0) for i in range(2)] == ['200', '1000'], \
        'The slit IDs should be sorted numerically'

    # Zoomed out: the first slit zooms in to the level of the widest slit
    fi.zoom_fit()
    fi.set_pan(10., 123.4)
    fit_scale = fi.get_scale()
    # Click the row: a new selection, and then the click itself
    tv.setCurrentItem(tv.topLevelItem(1))
    tv.itemClicked.emit(tv.topLevelItem(1), 0)
    pv._update(duration=0.05)
    assert np.allclose(fi.get_pan()[:2], (310., 123.4)), \
        'Clicking a slit should pan across to its center, at the same spectral position'
    scale = fi.get_scale()
    assert scale > fit_scale, 'Clicking a slit when zoomed out should zoom in'

    tv.setCurrentItem(tv.topLevelItem(0))
    tv.itemClicked.emit(tv.topLevelItem(0), 0)
    pv._update(duration=0.05)
    assert np.allclose(fi.get_pan()[:2], (100., 123.4)), 'Clicking another slit should pan to it'
    assert np.isclose(fi.get_scale(), scale), 'The zoom should be the same for all slits'

    fi.scale_to(2*scale, 2*scale)
    fi.set_pan(0., 50.)
    tv.itemClicked.emit(tv.topLevelItem(0), 0)
    pv._update(duration=0.05)
    assert np.allclose(fi.get_pan()[:2], (100., 50.)), \
        'Clicking the selected slit should pan back to it'
    assert np.isclose(fi.get_scale(), 2*scale), 'A closer zoom set by the user should be kept'


def test_panel_sizing():
    pv = app.get_viewer()
    pane = pv.shell.ds.get_ws('right').get_widget()
    while not isinstance(pane.parentWidget(), QtWidgets.QSplitter):
        pane = pane.parentWidget()
    splitter = pane.parentWidget()
    pv.shell.w.root.resize(1400, 800)
    pv._update(duration=0.1)
    left, main, _ = splitter.sizes()
    splitter.setSizes([left, sum(splitter.sizes()) - left - 100, 100])
    pv._update(duration=0.1)
    assert splitter.sizes()[2] == 100, \
        'The right panel should be as narrow as the user likes, whatever its tabs hold'
    sizes = splitter.sizes()
    pv.shell.w.root.resize(1600, 800)
    pv._update(duration=0.1)
    assert splitter.sizes()[0] == sizes[0] and splitter.sizes()[2] == sizes[2], \
        'Resizing the window should only change the width of the images'


def test_align_channels():
    pv = app.get_viewer()
    pv.clear_all()
    for name in ['al_a1', 'al_a2', 'al_b1', 'al_b2']:
        display.show_image(np.zeros((100, 50)), chname=name, viewer=pv)
    display.show_image(np.zeros((300, 80)), chname='al_c', viewer=pv)
    # Two displays, each with its channels linked
    pv.set_wcs_match('al_a1', chnames=['al_a1', 'al_a2'])
    pv.set_wcs_match('al_b1', chnames=['al_b1', 'al_b2'])
    ref = pv.channel('al_a1').fitsimage
    ref.transform(False, False, True)
    ref.scale_to(3., 3.)
    ref.set_pan(20., 70.)
    c_pan = pv.channel('al_c').fitsimage.get_pan()[:2]
    aligned = pv.align_channels(chname='al_a1')
    pv._update(duration=0.05)
    assert sorted(aligned) == ['al_a2', 'al_b1', 'al_b2'], \
        'All channels with an image of the same shape should be aligned'
    assert pv._align_btn is not None, 'The channel toolbar should have an Align channels button'
    for name in ['al_b1', 'al_b2']:
        fi = pv.channel(name).fitsimage
        assert np.allclose(fi.get_pan()[:2], (20., 70.)) and np.isclose(fi.get_scale(), 3.) \
                and fi.get_transforms()[2], \
            'The pan, zoom, and orientation of the channel in view should be copied'
    assert np.allclose(pv.channel('al_c').fitsimage.get_pan()[:2], c_pan), \
        'A channel with an image of another shape should not be changed'
    ref.set_pan(5., 5.)
    assert np.allclose(pv.channel('al_b1').fitsimage.get_pan()[:2], (20., 70.)), \
        'Aligning should not link the channels of different displays'
    pv.channel('al_b1').fitsimage.set_pan(30., 40.)
    assert np.allclose(pv.channel('al_b2').fitsimage.get_pan()[:2], (30., 40.)), \
        'The channels of a display should stay linked after aligning'
    assert np.allclose(pv.channel('al_a1').fitsimage.get_pan()[:2], (5., 5.)), \
        'Moving an aligned display should not move the reference'

    # The key aligns all channels with the channel in view
    pv.shell.change_channel('al_a1')
    pv._update(duration=0.05)
    QTest.keyClick(
        ref.get_widget(), QtCore.Qt.Key.Key_A,
        QtCore.Qt.KeyboardModifier.ControlModifier | QtCore.Qt.KeyboardModifier.ShiftModifier
    )
    pv._update(duration=0.05)
    assert np.allclose(pv.channel('al_b1').fitsimage.get_pan()[:2], (5., 5.)), \
        f'{pv.align_key} should align the channels'


def test_chk_alignments(tmp_path):
    nspec, nspat, nalign, nslits = 60, 80, 3, 2
    traces = np.tile(10.*np.arange(1, nalign*nslits + 1), (nspec, 1))
    alignments = alignframe.Alignments(
        alignframe=np.ones((nspec, nspat)), nspec=nspec, nalign=nalign, nslits=nslits,
        traces=traces.reshape(nspec, nalign, nslits), PYP_SPEC='keck_kcwi',
        spat_id=np.arange(nslits)
    )
    alignments.set_paths(str(tmp_path), 'A', '1', 'DET01')
    alignments.to_file()

    pv = app.get_viewer()
    args = ChkAlignments.parse_args(options=[str(alignments.get_path()), '--chname', 'my_align'])
    job = jobs.RemoteJob(1, 'chk_alignments', args)
    calib.chk_alignments(pv.shell, args, job)
    pv._update(duration=0.05)
    assert 'my_align' in pv.channel_names(), 'The image should be shown in the channel requested'
    ch = pv.channel('my_align')
    assert ch.fitsimage.get_image().get_data().shape == (nspec, nspat), \
        'The alignment image should be shown'
    overlays = [
        overlay for view in pv.get_global_plugin('PypeItRemote').views
        for overlay in view.overlays if 'my_align' in view.chnames
    ]
    assert [overlay.name for overlay in overlays] == ['Alignment traces'], \
        'The alignment traces should be an overlay that can be hidden'
    assert overlays[0].kwargs['trace'].shape == (nspec, nalign*nslits), \
        'The traces of all the slits should be drawn'
    assert len(ch.fitsimage.get_canvas().get_tags_by_tag_pfx('pypeit_alignments')) > 0, \
        'The alignment traces should be drawn on the image'
