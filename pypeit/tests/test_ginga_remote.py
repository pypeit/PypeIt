"""
Tests for the PypeItRemote ginga plugin job logic, its request protocol, and
its client, without a GUI.
"""
import argparse
import logging
from pathlib import Path
import socket
import threading

from astropy.io import fits
import numpy as np
import pytest

from pypeit import __version__
from pypeit import alignframe
from pypeit import log
from pypeit import PypeItError
from pypeit import slittrace
from pypeit.display import calibfile
from pypeit.display import remote
from pypeit.display import views
from pypeit.display.viewer import jobs
from pypeit.display.viewer import slits
from pypeit.display.viewer import state
from pypeit.display.viewer.server import PypeItRemote
from pypeit.display.views import calib
from pypeit.display.views import spec1d
from pypeit.images import buildimage
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.mosaic import Mosaic
from pypeit.images.pypeitimage import PypeItCalibrationImage
from pypeit.scripts.ginga import PypeItGinga
from pypeit.scripts.scriptbase import PypeItDisplayScript
from pypeit.scripts.show_1dspec import Show1DSpec
from pypeit.scripts.show_2dspec import Show2DSpec
from pypeit.scripts.show_calib import ShowCalib
from pypeit.scripts.util import script_classes


class FakeShell:
    """
    Stand-in for the ginga shell: GUI calls run inline, and worker-thread
    calls run inline or on real threads.
    """
    def __init__(self, threaded=False):
        self.threaded = threaded
        self.threads = []
        self.logger = logging.getLogger('test_ginga_remote')
        self.errors = []

    def gui_call(self, method, *args, **kwargs):
        return method(*args, **kwargs)

    def gui_do(self, method, *args, **kwargs):
        return method(*args, **kwargs)

    def show_error(self, message):
        self.errors.append(message)

    def nongui_do(self, method, *args, **kwargs):
        if not self.threaded:
            return method(*args, **kwargs)
        thread = threading.Thread(target=method, args=args, kwargs=kwargs)
        self.threads.append(thread)
        thread.start()

    def join(self):
        for thread in self.threads:
            thread.join(timeout=10)


def _free_port():
    with socket.socket() as s:
        s.bind(('127.0.0.1', 0))
        return s.getsockname()[1]


@pytest.fixture
def server():
    """
    A PypeItRemote plugin serving requests on a free local port, with a fake
    ginga shell.  Yields a function that sets its handlers and returns the
    plugin and the port.
    """
    plugins = []

    def start(handlers, threaded=False):
        # NOTE: Bypass the ginga plugin constructor, which needs a viewer
        plugin = object.__new__(PypeItRemote)
        plugin.logger = logging.getLogger('test_ginga_remote')
        plugin.jobs = jobs.JobManager(FakeShell(threaded=threaded), handlers, logger=plugin.logger)
        plugin.views = []
        plugin._server = None
        plugin._thread = None
        plugin._stop = threading.Event()
        sock = socket.socket()
        sock.bind(('127.0.0.1', 0))
        sock.listen(4)
        port = sock.getsockname()[1]
        plugin.serve(sock)
        plugins.append(plugin)
        return plugin, port

    yield start
    for plugin in plugins:
        plugin.stop_serving()
        plugin.jobs.fv.join()


# ----------------------------------------------------------------------
# Jobs


def test_submit_runs_handler():
    received = {}

    def handler(fv, args, job):
        received['args'] = args
        received['fv'] = fv

    fv = FakeShell()
    manager = jobs.JobManager(fv, {'show': handler})
    status = manager.submit('show', dict(file='/a/b.fits', det=None), __version__)
    assert status['state'] == 'done', 'A handler that returns normally should finish the job'
    assert status['warnings'] == [], 'Matching versions should not produce a warning'
    assert isinstance(received['args'], argparse.Namespace), \
        'The handler should receive an argparse.Namespace'
    assert received['args'].file == '/a/b.fits', 'String arguments should be passed through'
    assert received['args'].det is None, 'None arguments should be passed through'
    assert received['fv'] is fv, 'The handler should receive the ginga shell'
    assert manager.status(status['id'])['state'] == 'done', \
        'status() should report the same state as submit()'


def test_submit_unknown_command():
    manager = jobs.JobManager(FakeShell(), {'show': lambda fv, args, job: None})
    status = manager.submit('nope', {}, __version__)
    assert status['state'] == 'error', 'An unknown command should be an error'
    assert 'nope' in status['message'] and 'show' in status['message'], \
        'The error should name the unknown command and the available commands'


def test_submit_bad_args():
    manager = jobs.JobManager(FakeShell(), {'show': lambda fv, args, job: None})
    status = manager.submit('show', None, __version__)
    assert status['state'] == 'error', 'Arguments that are not a dictionary should be an error'


def test_handler_errors():
    def pypeit_error(fv, args, job):
        raise PypeItError('bad file')

    def other_error(fv, args, job):
        raise ValueError('bad value')

    manager = jobs.JobManager(
        FakeShell(), {'a': pypeit_error, 'b': other_error}, logger=logging.getLogger('quiet')
    )
    status = manager.submit('a', {}, __version__)
    assert status['state'] == 'error', 'A PypeItError should end the job with an error'
    assert status['message'] == 'bad file', 'A PypeItError message should be passed unchanged'
    status = manager.submit('b', {}, __version__)
    assert status['state'] == 'error', 'Any other exception should end the job with an error'
    assert status['message'] == 'ValueError: bad value', \
        'Other exceptions should be reported with their type'


def test_version_mismatch_warning():
    manager = jobs.JobManager(FakeShell(), {'show': lambda fv, args, job: None})
    status = manager.submit('show', {}, '0.0.0')
    assert status['state'] == 'done', 'A version mismatch should not stop the command'
    assert len(status['warnings']) == 1 and '0.0.0' in status['warnings'][0], \
        'A version mismatch should produce one warning naming the script version'


def test_log_warnings_are_collected():
    def handler(fv, args, job):
        log.warning('slit file missing')
        log.info('just information')

    manager = jobs.JobManager(FakeShell(), {'show': handler})
    status = manager.submit('show', {}, __version__)
    assert status['warnings'] == ['slit file missing'], \
        'Warnings logged by the job thread, and only warnings, should be reported'
    assert all(not isinstance(h, jobs._JobLogHandler) for h in log.handlers), \
        'The job log handler should be removed when the job finishes'


def _slow_manager():
    """A job manager with a 'slow' command that waits for an event."""
    started = threading.Event()
    release = threading.Event()

    def slow(fv, args, job):
        started.set()
        release.wait(timeout=10)
        job.check_cancel()

    fv = FakeShell(threaded=True)
    manager = jobs.JobManager(fv, {'slow': slow, 'fast': lambda fv, args, job: None})
    return manager, fv, started, release


def test_last_command_wins():
    manager, fv, started, release = _slow_manager()
    first = manager.submit('slow', {}, __version__)
    assert started.wait(timeout=10), 'The first job should start'
    second = manager.submit('fast', {}, __version__)
    release.set()
    fv.join()
    assert manager.status(first['id'])['state'] == 'canceled', \
        'A running job should be canceled when a command that replaces the display is ' \
        'submitted'
    assert manager.status(second['id'])['state'] == 'done', \
        'The newest command should run after the canceled one stops'
    assert manager.status(first['id'])['message'] == 'Superseded by a newer command.', \
        'A job canceled by a newer command should say so'


def test_adding_command_waits():
    manager, fv, started, release = _slow_manager()
    first = manager.submit('slow', {}, __version__)
    assert started.wait(timeout=10), 'The first job should start'
    second = manager.submit('fast', {}, __version__, replace=False)
    release.set()
    fv.join()
    assert manager.status(first['id'])['state'] == 'done', \
        'A command that adds to the display (--no_clear) should not cancel earlier jobs'
    assert manager.status(second['id'])['state'] == 'done', \
        'A command that adds to the display should run after the earlier jobs'


def test_cancel():
    def handler(fv, args, job):
        job.cancel()
        job.check_cancel()

    manager = jobs.JobManager(FakeShell(), {'show': handler})
    status = manager.submit('show', {}, __version__)
    assert status['state'] == 'canceled', 'check_cancel() should stop a canceled job'
    assert manager.cancel(999)['state'] == 'error', 'Cancelling an unknown job should be an error'


def test_cancel_by_user():
    manager, fv, started, release = _slow_manager()
    running = manager.submit('slow', {}, __version__)
    assert started.wait(timeout=10), 'The first job should start'
    queued = manager.submit('fast', {}, __version__, replace=False)
    for status in (running, queued):
        manager.cancel(status['id'])
    # A later reason does not replace the first one
    manager.submit('fast', {}, __version__)
    release.set()
    fv.join()
    for name, status in (('running', running), ('queued', queued)):
        status = manager.status(status['id'])
        assert status['state'] == 'canceled', f'The {name} job should be canceled'
        assert 'Ctrl-C' in status['message'], \
            f'The {name} job should report that the user canceled it'


def test_cancel_all():
    manager, fv, started, release = _slow_manager()
    running = manager.submit('slow', {}, __version__)
    assert started.wait(timeout=10), 'The first job should start'
    manager.cancel_all()
    release.set()
    fv.join()
    status = manager.status(running['id'])
    assert status['state'] == 'canceled', 'Closing the viewer should cancel the running job'
    assert status['message'] == 'The viewer was closed.', \
        'A job canceled because the viewer closed should say so'


def test_old_jobs_are_forgotten():
    manager = jobs.JobManager(
        FakeShell(), {'show': lambda fv, args, job: None}, max_jobs=5
    )
    ids = [manager.submit('show', {}, __version__)['id'] for i in range(12)]
    assert len(manager.jobs) == 5, 'Only max_jobs jobs should be kept'
    assert ids[-1] in manager.jobs, 'The newest job should be kept'
    assert manager.status(ids[0])['state'] == 'error', 'A forgotten job should be unknown'


def test_waiting_jobs():
    def handler(fv, args, job):
        job.wait_for_user(message='check the sky')

    reported = []
    manager = jobs.JobManager(FakeShell(), {'debug': handler, 'show': lambda fv, args, job: None})
    manager.waiting_callback = reported.append
    status = manager.submit('debug', {}, __version__, replace=False)
    assert status['state'] == 'waiting', \
        'A job that waits for the user should stay in the waiting state after its handler'
    assert reported[-1] == ['check the sky'], 'The viewer should be told what to check'
    assert manager.continue_waiting() == 1, 'Continue should finish the waiting job'
    assert manager.status(status['id'])['state'] == 'done', \
        'A waiting job should be done after the user presses Continue'
    assert reported[-1] == [], 'The viewer should be told that nothing waits anymore'

    status = manager.submit('debug', {}, __version__, replace=False)
    manager.submit('show', {}, __version__)
    assert manager.status(status['id'])['state'] == 'canceled', \
        'A command that replaces the display should end the wait'

    status = manager.submit('debug', {}, __version__, replace=False)
    assert manager.cancel(status['id'])['state'] == 'canceled', \
        'A waiting job canceled by its script (e.g., Ctrl-C) should be canceled'


def test_notify_shows_error_in_ginga():
    def handler(fv, args, job):
        raise PypeItError('cannot read')

    fv = FakeShell()
    manager = jobs.JobManager(fv, {'show': handler})
    manager.submit('show', {}, __version__)
    assert fv.errors == [], 'Errors of commands from a script should only go to the script'
    manager.submit('show', {}, __version__, notify=True)
    assert fv.errors == ['show failed: cannot read'], \
        'Errors of commands submitted from inside ginga should be shown in ginga'


# ----------------------------------------------------------------------
# Client and protocol


def test_args_to_dict():
    args = argparse.Namespace(file='spec2d.fits', slits=None, det='DET01', flag=True)
    decoded = remote.args_to_dict(args, path_args=['file', 'slits'])
    assert decoded['file'] == str(Path('spec2d.fits').absolute()), \
        'Path arguments should be made absolute'
    assert decoded['slits'] is None, 'Path arguments that are None should stay None'
    assert decoded['det'] == 'DET01' and decoded['flag'] is True, \
        'Other arguments should be unchanged'


def test_no_viewer():
    port = _free_port()
    assert remote.ping(port=port) is None, 'Nothing should answer on a free port'
    with pytest.raises(remote.ViewerNotRunning):
        remote.send_command('show', {}, port=port, start=False)


def test_ping(server):
    plugin, port = server({})
    reply = remote.ping(port=port)
    assert reply['version'] == __version__, 'The viewer should report its PypeIt version'
    with pytest.raises(PypeItError, match='Unknown request'):
        remote.request(dict(method='nope'), port=port)


def _other_user():
    return dict(version=__version__, pid=1, user='another user')


def test_find_viewer(server, monkeypatch):
    other, other_port = server({})
    other.ping = _other_user
    _, port1 = server({})
    _, port2 = server({})
    ports = [_free_port(), other_port, port1, port2]
    monkeypatch.setattr(remote, 'get_ports', lambda: ports)
    assert remote.find_viewer()[0] == port1, \
        'The first viewer of this user should be found, skipping those of other users'
    assert remote.connect(start=False) == port1, 'The viewer found should be used by default'
    assert remote.connect(port=port2, start=False) == port2, \
        'The port provided should be used instead of the first viewer'
    with pytest.raises(PypeItError, match='another user'):
        remote.connect(port=other_port, start=False)
    monkeypatch.setattr(remote, 'get_ports', lambda: ports[:2])
    assert remote.find_viewer() == (None, None), \
        'No viewer should be found if only other users have one'
    with pytest.raises(remote.ViewerNotRunning):
        remote.connect(start=False)


def test_two_viewers(server, monkeypatch):
    received = []
    _, port1 = server({'show': lambda fv, args, job: received.append('first')})
    _, port2 = server({'show': lambda fv, args, job: received.append('second')})
    monkeypatch.setattr(remote, 'get_ports', lambda: [port1, port2])
    remote.send_command('show', {}, start=False)
    remote.send_command('show', {}, port=port2, start=False)
    remote.send_command('show', {}, start=False)
    assert received == ['first', 'second', 'first'], \
        'Commands should go to the first viewer, unless the port is provided'


def test_spawn_viewer_port(monkeypatch):
    cmds = []
    monkeypatch.setattr(remote.subprocess, 'Popen', lambda cmd, **kwargs: cmds.append(cmd))
    remote.spawn_viewer()
    remote.spawn_viewer(port=9920)
    assert '--port' not in cmds[0], 'By default, the new viewer should find a free port'
    assert cmds[1][-2:] == ['--port', '9920'], 'The new viewer should use the port provided'


def test_connect_while_waiting(monkeypatch):
    # The new viewer answers the second time it is searched for
    replies = [(None, None), (None, None), (9919, dict(user=remote.get_user()))]
    monkeypatch.setattr(remote, 'find_viewer', lambda: replies.pop(0))
    monkeypatch.setattr(remote, 'spawn_viewer', lambda port=None: None)
    calls = []
    port = remote.connect(while_waiting=lambda: calls.append(1))
    assert port == 9919, 'The port of the new viewer should be returned'
    assert len(calls) == 2, 'The function should be called each time while waiting'


def test_display_scripts():
    scripts = script_classes()
    assert 'pypeit_scriptbase' not in scripts, 'The base classes are not scripts'
    display_scripts = [c for c in scripts.values() if issubclass(c, PypeItDisplayScript)]
    # Each command, except for the displays of the reduction code, has a script
    commands = {f'pypeit_{command}' for command in views.get_handlers()}
    assert {c.name() for c in display_scripts} == commands - {'pypeit_debug'}, \
        'All the scripts that send displays to the viewer should share the same options'
    for script in display_scripts:
        options = script.get_parser()._option_string_actions
        assert {'--no_clear', '--timeout', '--port'} <= set(options), \
            f'{script.name()} should have the options of the display scripts'


def test_port_help():
    ports = remote.get_ports()
    expected = f'between {ports[0]} and {ports[-1]}'
    for script in [PypeItGinga, Show2DSpec]:
        help_text = ' '.join(script.get_parser().format_help().split())
        assert expected in help_text, \
            f'The help of {script.name()} should give the ports that are searched'


def test_open_server(server, monkeypatch):
    other, other_port = server({})
    other.ping = _other_user
    free = _free_port()
    monkeypatch.setattr(remote, 'get_ports', lambda: [other_port, free])
    sock = remote.open_server()
    assert sock.getsockname()[1] == free, \
        'A new viewer should use the first port that is not used'
    sock.close()
    with pytest.raises(PypeItError, match='another program'):
        remote.open_server(port=other_port)
    monkeypatch.setattr(remote, 'get_ports', lambda: [other_port])
    with pytest.raises(PypeItError, match='all used'):
        remote.open_server()

    _, port = server({})
    monkeypatch.setattr(remote, 'get_ports', lambda: [free, port])
    with pytest.raises(PypeItError, match='already running'):
        remote.open_server()
    with pytest.raises(PypeItError, match='already running'):
        remote.open_server(port=port)
    sock = remote.open_server(port=free)
    assert sock.getsockname()[1] == free, 'A second viewer should be allowed with a given port'
    sock.close()


def test_send_command_done(server, caplog):
    received = {}

    def handler(fv, args, job):
        received['file'] = args.file
        log.warning('watch out')

    plugin, port = server({'show': handler})
    with caplog.at_level(logging.WARNING, logger='pypeit'):
        status = remote.send_command(
            'show', dict(file='a.fits'), path_args=['file'], port=port, start=False
        )
    assert status['state'] == 'done', 'send_command should return the finished status'
    assert received['file'] == str(Path('a.fits').absolute()), \
        'The viewer should receive absolute paths'
    assert 'watch out' in caplog.text, 'Job warnings should be logged by the client'


def test_send_command_error(server):
    def handler(fv, args, job):
        raise PypeItError('no such detector')

    plugin, port = server({'show': handler})
    with pytest.raises(PypeItError, match='no such detector'):
        remote.send_command('show', {}, port=port, start=False)


def test_send_command_timeout(server):
    release = threading.Event()

    def handler(fv, args, job):
        release.wait(timeout=10)

    plugin, port = server({'show': handler}, threaded=True)
    status = remote.send_command(
        'show', {}, timeout=0.2, poll_interval=0.05, port=port, start=False
    )
    release.set()
    assert status['state'] in ('queued', 'running'), \
        'On timeout, send_command should return without waiting for the job'


def test_send_command_interrupted(server, monkeypatch, caplog):
    def handler(fv, args, job):
        job.wait_for_user()

    def interrupt(seconds):
        raise KeyboardInterrupt

    plugin, port = server({'debug': handler})
    # Press Ctrl-C while the script waits for the viewer
    monkeypatch.setattr(remote.time, 'sleep', interrupt)
    with caplog.at_level(logging.WARNING), pytest.raises(KeyboardInterrupt):
        remote.send_command('debug', {}, port=port, start=False)
    status = plugin.jobs.status(1)
    assert status['state'] == 'canceled', 'Ctrl-C should cancel the job in the viewer'
    assert 'Ctrl-C' in status['message'], 'The job should report that the user canceled it'
    assert 'debug was canceled by the user' in caplog.text, \
        'The terminal should report that the command was canceled'


def test_send_command_waits_for_continue(server):
    def handler(fv, args, job):
        job.wait_for_user(message='check')

    plugin, port = server({'debug': handler}, threaded=True)
    result = {}
    thread = threading.Thread(
        target=lambda: result.update(
            status=remote.send_command(
                'debug', {}, replace=False, timeout=None, poll_interval=0.02, port=port,
                start=False
            )
        )
    )
    thread.start()
    for i in range(500):
        if len(plugin.jobs.waiting_jobs()) > 0:
            break
        thread.join(timeout=0.01)
    assert thread.is_alive(), 'The script should wait while the job waits for the user'
    plugin.jobs.continue_waiting()
    thread.join(timeout=10)
    assert result['status']['state'] == 'done', \
        'The script should continue when the user presses Continue'


# ----------------------------------------------------------------------
# Handlers


def test_handlers_are_registered():
    handlers = views.get_handlers()
    for command in [
        'show_1dspec', 'show_2dspec', 'show_calib', 'chk_alignments', 'chk_edges', 'chk_flats',
        'chk_tilts', 'view_fits', 'show_pixflat', 'chk_scattlight', 'debug'
    ]:
        assert command in handlers, f'{command} should have a handler'
    assert 'qlview' not in handlers, 'pypeit_qlview should open its own window'
    assert all(callable(h) for h in handlers.values()), 'Every handler should be callable'


def test_spec1d_extension(tmp_path):
    ofile = tmp_path / 'spec1d.fits'
    hdus = [fits.PrimaryHDU()]
    for name, columns in [
        ('SPAT0100-SLIT0001-DET01', ['OPT_WAVE', 'BOX_WAVE']),
        ('SPAT0200-SLIT0002-DET01', ['BOX_WAVE'])
    ]:
        hdu = fits.BinTableHDU.from_columns(
            [fits.Column(name=c, format='D', array=np.arange(3.)) for c in columns], name=name
        )
        hdu.header['DMODCLS'] = 'SpecObj'
        hdu.header['NAME'] = name
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(ofile)
    assert spec1d.spec1d_extension(ofile) == 0, \
        'The default extension 1 should select the first spectrum'
    assert spec1d.spec1d_extension(ofile, obj='SPAT0100-SLIT0001-DET01') == 0, \
        'A spectrum should be selectable by name'
    assert spec1d.spec1d_extension(ofile, exten=2, extract='BOX') == 1, \
        'A spectrum should be selectable by 1-based extension number'
    with pytest.raises(PypeItError, match='2 spectra'):
        spec1d.spec1d_extension(ofile, exten=3)
    with pytest.raises(PypeItError, match='2 spectra'):
        spec1d.spec1d_extension(ofile, exten=0)
    with pytest.raises(PypeItError, match='--list'):
        spec1d.spec1d_extension(ofile, obj='nope')
    with pytest.raises(PypeItError, match='BOX'):
        spec1d.spec1d_extension(ofile, exten=2)


def _write_spectrum(ofile, dmodcls, columns, **cards):
    """Write a file with a single spectrum with the given columns."""
    hdu = fits.BinTableHDU.from_columns(
        [fits.Column(name=c, format='D', array=np.arange(3.)) for c in columns], name='SPECTRUM'
    )
    hdu.header['DMODCLS'] = dmodcls
    for key, value in cards.items():
        hdu.header[key] = value
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(ofile)
    return ofile


def test_show_1dspec_flux_warning(tmp_path, monkeypatch):
    counts = _write_spectrum(tmp_path / 'counts.fits', 'SpecObj', ['OPT_WAVE', 'BOX_WAVE'])
    # Only the optimal extraction is flux calibrated
    flux = _write_spectrum(
        tmp_path / 'flux.fits', 'SpecObj', ['OPT_WAVE', 'OPT_FLAM_IVAR', 'BOX_WAVE']
    )
    one_counts = _write_spectrum(tmp_path / 'one_counts.fits', 'OneSpec', ['wave'], FLUXED=False)
    one_flux = _write_spectrum(tmp_path / 'one_flux.fits', 'OneSpec', ['wave'], FLUXED=True)

    monkeypatch.setattr(spec1d, '_start_spec1dview', lambda fv, args, filename, params: 'test')
    fv = FakeShell()
    fv.load_file = lambda filename, chname=None, wait=False: None
    manager = jobs.JobManager(fv, {'show_1dspec': spec1d.show_1dspec})
    for ofile, options, warns in [
        (counts, ['--flux'], True), (counts, [], False), (flux, ['--flux'], False),
        (flux, ['--flux', '--extract', 'BOX'], True), (one_counts, ['--flux'], True),
        (one_counts, [], False), (one_flux, ['--flux'], False)
    ]:
        args = Show1DSpec.parse_args(options=[str(ofile)] + options)
        status = manager.submit('show_1dspec', vars(args), __version__)
        case = f'{ofile.name} {" ".join(options)}'
        assert status['state'] == 'done', f'The spectrum should be shown: {case}'
        assert any('not flux calibrated' in w for w in status['warnings']) == warns, \
            f'There should be {"a" if warns else "no"} warning about --flux: {case}'


def test_find_slits_file(tmp_path):
    name = slittrace.SlitTraceSet.construct_file_name('A_0_DET01')
    recorded = tmp_path / 'recorded'
    moved = tmp_path / 'moved'
    recorded.mkdir()
    moved.mkdir()
    assert slits.find_slits_file('A_0_DET01', str(recorded), moved) is None, \
        'No slits file should be found when none exists'
    (moved / name).touch()
    assert slits.find_slits_file('A_0_DET01', str(recorded), moved) == moved / name, \
        'The slits file next to the calibration file should be found if the recorded one is ' \
        'missing'
    (recorded / name).touch()
    assert slits.find_slits_file('A_0_DET01', str(recorded), moved) \
                == recorded / name, 'The slits file in the recorded directory should come first'
    assert slits.find_slits_file(None, str(recorded), moved) is None, \
        'Without a calibration key, no slits file can be found'


def test_read_slits_unreadable(tmp_path):
    bad = tmp_path / 'Slits_A_0_DET01.fits.gz'
    bad.write_text('not a fits file')
    assert slits.read_slits(None) is None, 'No file should give no slits'
    assert slits.read_slits(bad) is None, \
        'An unreadable slits file should give no slits rather than an error'


def _write_image(ofile, dmodcls=None):
    """Write a file with a single image extension of the given class."""
    hdu = fits.ImageHDU(data=np.arange(12, dtype=float).reshape(3,4), name='SOMETHING')
    if dmodcls is not None:
        hdu.header['DMODCLS'] = dmodcls
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(ofile)
    return ofile


def test_read_calib_image(tmp_path):
    img = np.arange(12, dtype=float).reshape(3,4)
    bias = tmp_path / 'Bias_A_0_DET01.fits'
    buildimage.BiasImage(
        image=img, ivar=np.ones_like(img), PYP_SPEC='shane_kast_blue'
    ).to_file(bias)
    calib_image = calib.read_calib_image(bias)
    assert np.array_equal(calib_image['image'], img), 'The Bias image should be read'
    assert np.array_equal(calib_image['ivar'], np.ones_like(img)), \
        'The inverse variance of the Bias should be read'

    align = tmp_path / 'Alignment_A_0_DET01.fits'
    alignframe.Alignments(
        alignframe=img, nspec=3, nalign=1, nslits=1, traces=np.ones((3,1,1)),
        PYP_SPEC='keck_kcwi', spat_id=np.array([2])
    ).to_file(align)
    calib_image = calib.read_calib_image(align)
    assert np.array_equal(calib_image['image'], img), 'The Alignment image should be read'
    assert calib_image['ivar'] is None and calib_image['mask'] is None, \
        'An Alignment file has no inverse variance or mask'

    # An Arc file that cannot be parsed
    old = _write_image(tmp_path / 'old.fits', dmodcls='ArcImage')
    with pytest.raises(PypeItError):
        calib.read_calib_image(old)
    assert np.array_equal(calib.read_calib_image(old, chk_version=False)['image'], img), \
        'With --try_old, the first image of a file that cannot be parsed should be read'


@pytest.mark.parametrize('chk_version', [True, False])
def test_read_calib_image_refused(tmp_path, chk_version):
    for dmodcls, script in [
        (None, 'pypeit_view_fits'), ('SomethingNew', 'pypeit_view_fits'),
        ('Spec2DObj', 'pypeit_show_2dspec'), ('SpecObj', 'pypeit_show_1dspec'),
        ('WaveCalib', 'pypeit_chk_wavecalib'), ('FlatImages', 'pypeit_chk_flats')
    ]:
        ofile = _write_image(tmp_path / f'{dmodcls}.fits', dmodcls=dmodcls)
        assert calibfile.calib_class(ofile) == dmodcls, 'The class should be read from the header'
        with pytest.raises(PypeItError, match=f'Use {script}'):
            # Refused with and without --try_old
            calib.read_calib_image(ofile, chk_version=chk_version)


def test_single_image_class(tmp_path):
    # All the calibration images that PypeIt can write should be accepted
    clsnames = [
        name for name, cls in vars(buildimage).items()
        if isinstance(cls, type) and issubclass(cls, PypeItCalibrationImage)
    ] + ['Alignments']
    assert 'BiasImage' in clsnames, 'The single-image calibration classes should be found'
    for clsname in clsnames:
        ofile = _write_image(tmp_path / f'{clsname}.fits', dmodcls=clsname)
        assert calibfile.single_image_class(ofile) == clsname, \
            f'pypeit_show_calib should accept {clsname} files'


def test_show_calib_refused_without_viewer(tmp_path, monkeypatch):
    sent = []
    monkeypatch.setattr(remote, 'send_command', lambda *args, **kwargs: sent.append(args[0]))
    spec2d = _write_image(tmp_path / 'spec2d.fits', dmodcls='Spec2DObj')
    with pytest.raises(PypeItError, match='Use pypeit_show_2dspec'):
        ShowCalib.main(ShowCalib.parse_args([str(spec2d)]))
    assert len(sent) == 0, 'A refused file should not be sent to (or open) a viewer'
    arc = _write_image(tmp_path / 'Arc_A_0_DET01.fits', dmodcls='ArcImage')
    ShowCalib.main(ShowCalib.parse_args([str(arc)]))
    assert sent == ['show_calib'], 'A calibration image should be sent to the viewer'


def _detector(det):
    """Create a detector with the minimum metadata."""
    return DetectorContainer(
        dataext=det, specaxis=0, specflip=False, spatflip=False, platescale=0.1,
        saturation=65535., mincounts=-1e10, nonlinear=0.9, numamplifiers=1,
        gain=np.array([1.]), ronoise=np.array([1.]), det=det, binning='1,1'
    )


def test_read_calib_image_detectors(tmp_path):
    # The images of detectors 1 and 5 of a mosaic
    img = np.arange(24, dtype=float).reshape(2,3,4)
    mosaic = Mosaic(
        1, np.array([_detector(1), _detector(5)]), (3,8), np.zeros((2,2)), np.zeros(2),
        np.tile(np.eye(3), (2,1,1)), 0
    )
    bias = tmp_path / 'Bias_A_0_MSC01.fits'
    buildimage.BiasImage(
        image=img, ivar=img + 1, detector=mosaic, PYP_SPEC='keck_deimos'
    ).to_file(bias)
    for det, indx in [(None, 0), ('DET01', 0), ('DET05', 1), ('5', 1)]:
        calib_image = calib.read_calib_image(bias, det=det)
        assert calib_image['detectors'] == ['DET01', 'DET05'], \
            'The detector names should be read from the mosaic'
        assert calib_image['detname'] == ['DET01', 'DET05'][indx], \
            f'--det {det} should select the correct detector'
        assert np.array_equal(calib_image['image'], img[indx]), \
            'The image of the selected detector should be read'
        assert np.array_equal(calib_image['ivar'], img[indx] + 1), \
            'The inverse variance of the selected detector should be read'
    with pytest.raises(PypeItError, match='DET01, DET05'):
        # The available detectors are listed
        calib.read_calib_image(bias, det='2')

    # A file that cannot be parsed, so that its detectors are unknown
    old = tmp_path / 'old.fits'
    hdu = fits.ImageHDU(data=img, name='SOMETHING')
    hdu.header['DMODCLS'] = 'BiasImage'
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(old)
    calib_image = calib.read_calib_image(old, det='2', chk_version=False)
    assert calib_image['detectors'] == ['1', '2'], 'Unknown detectors should be numbered'
    assert np.array_equal(calib_image['image'], img[1]), 'The second image should be read'

    single = _write_image(tmp_path / 'single.fits', dmodcls='BiasImage')
    calib_image = calib.read_calib_image(single, det='2', chk_version=False)
    assert calib_image['detectors'] == [] and calib_image['detname'] is None, \
        'A single image has no detectors to choose from'


def test_calib_class(tmp_path):
    hdus = []
    for name, clsname in [('TRACE_IMAGE', 'TraceImage'), ('TRACEBPM', 'EdgeTraceSet')]:
        hdu = fits.ImageHDU(data=np.zeros((3,4)), name=name)
        hdu.header['DMODCLS'] = clsname
        hdus.append(hdu)
    edges = tmp_path / 'Edges_A_0_DET01.fits'
    fits.HDUList([fits.PrimaryHDU()] + hdus).writeto(edges)
    assert calibfile.calib_class(edges) == 'EdgeTraceSet', \
        'An Edges file should be identified even though it starts with its TraceImage'
    args = argparse.Namespace(file=str(edges), det=None, try_old=False, clear=True)
    with pytest.raises(PypeItError, match='Use pypeit_chk_edges'):
        # The file is rejected before the viewer is used
        calib.show_calib(None, args, None)
    arc = tmp_path / 'Arc_A_0_DET01.fits'
    hdu = fits.ImageHDU(data=np.zeros((3,4)), name='ARC_IMAGE')
    hdu.header['DMODCLS'] = 'ArcImage'
    other = fits.ImageHDU(data=np.zeros((3,4)), name='ARC_FULLMASK')
    other.header['DMODCLS'] = 'ImageBitMaskArray'
    fits.HDUList([fits.PrimaryHDU(), hdu, other]).writeto(arc)
    assert calibfile.calib_class(arc) == 'ArcImage', \
        'A single-image calibration should be identified by its first extension'


class FakeChannels:
    """Stand-in for the ginga shell with only channel names."""
    def __init__(self, names, views=None):
        self.names = names
        self.gpmon = self
        self.views = [] if views is None else views

    def get_channel_names(self):
        return self.names

    def has_channel(self, name):
        return name in self.names

    def get_plugin(self, name):
        assert name == 'PypeItRemote', 'Only the PypeItRemote plugin is used'
        return self


def test_channel_suffix():
    names = ['sciimg-DET01', 'skysub-DET01']
    fv = FakeChannels(['sciimg-DET01', 'skysub-DET01', 'sciimg-DET01 (2)'])
    clear = argparse.Namespace(clear=True)
    keep = argparse.Namespace(clear=False)
    assert state.channel_suffix(fv, clear, 'show_2dspec', '/a.fits', names) == '', \
        'Without --no_clear, the channels are replaced'
    assert state.channel_suffix(fv, keep, 'show_2dspec', '/a.fits', names) == ' (3)', \
        'With --no_clear, channel names in use should get the first unused suffix'
    assert state.channel_suffix(fv, keep, 'show_2dspec', '/a.fits', ['resid-DET01']) == '', \
        'With --no_clear, names not in use should not get a suffix'
    replace = argparse.Namespace(clear=False, replace_channels=names, channel_suffix=' (2)')
    assert state.channel_suffix(fv, replace, 'show_2dspec', '/a.fits', names) \
                == ' (2)', 'A view plugin re-running its command should keep its suffix'

    view_state = state.ViewState('show_2dspec', keep, '/a.fits')
    view_state.chnames = list(names)
    fv.views.append(view_state)
    assert state.channel_suffix(fv, keep, 'show_2dspec', '/a.fits', names) == '', \
        'Showing the same file again with --no_clear should reuse its channels'
    assert state.channel_suffix(fv, keep, 'show_2dspec', '/b.fits', names) == ' (3)', \
        'Showing another file with --no_clear should not reuse the channels'


def test_slit_table():
    nspec = 100
    left = np.column_stack([np.full(nspec, 10.), np.linspace(50., 60., num=nspec)])
    right = left + 20.
    table = slits.SlitTable(left, right, slit_ids=[20, 20], maskdef_ids=[5], id_name='Order')
    rows = table.rows()
    assert [r['index'] for r in rows] == [0, 1], \
        'Rows should be indexed by their position, so that equal IDs are not merged'
    assert [r['id'] for r in rows] == [20, 20], 'Rows should carry the slit IDs'
    assert rows[0]['center'] == 20. and rows[0]['width'] == 20., \
        'Rows should give the slit center and width at the middle of the spectrum'
    assert rows[0]['maskdef_id'] is None, 'maskdef IDs of the wrong length should be ignored'
    x, y, width = table.position(1, spec=0.)
    assert (x, y, width) == (60., 0., 20.), \
        'The slit position should be evaluated at the requested spectral row'
    x, y, width = table.position(1, spec=1e4)
    assert y == nspec // 2, 'A spectral position off the image should use the middle row'
