"""
Client side of the :class:`~pypeit.display.pypeit_remote.PypeItRemote` ginga
plugin.

The PypeIt display scripts (e.g., ``pypeit_show_2dspec``) do not display
anything themselves.  They send their parsed command-line arguments to a
long-lived PypeIt viewer (started with ``pypeit_ginga``, or automatically by
the first script that needs one), which reads the files and displays them.
The script waits until the display is done, reports any warnings or errors
from the viewer in the terminal, and returns.

Scripts and viewer talk over a local TCP port (``PYPEIT_GINGA_PORT``, by
default 9919; see :func:`~pypeit.display.viewer.get_port`).  Each request is a
single line of JSON, answered by a single line of JSON:

- ``{"method": "ping"}``: check that a viewer is listening; the reply
  includes the PypeIt version it runs.

- ``{"method": "submit", "command": ..., "args": {...}, "version": ...,
  "replace": ...}``: queue a display command; the reply is the status of the
  new job.

- ``{"method": "status", "job_id": ...}``: return the status of a job.

- ``{"method": "cancel", "job_id": ...}``: ask a job to stop.

Replies are ``{"ok": true, "result": ...}`` or ``{"ok": false, "error":
...}``.  Only file paths and options are sent; never image data.

This module does not import ginga, so the scripts start quickly.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

from pypeit import __version__
from pypeit import log
from pypeit import PypeItError


def get_port():
    """
    Return the local port used to talk to the PypeIt viewer.

    Returns
    -------
    :obj:`int`
        ``PYPEIT_GINGA_PORT`` if defined, otherwise 9919.
    """
    return int(os.environ.get('PYPEIT_GINGA_PORT', 9919))


class ViewerNotRunning(PypeItError):
    """
    Raised when no PypeIt viewer is listening on the port.
    """
    pass


def request(message, port=None, timeout=10.):
    """
    Send one request to the PypeIt viewer and return its reply.

    Parameters
    ----------
    message : :obj:`dict`
        The request; must include the ``method``.  Must be JSON serializable.
    port : :obj:`int`, optional
        Port of the viewer.  If None, use :func:`get_port`.
    timeout : :obj:`float`, optional
        Number of seconds to wait for the reply.

    Returns
    -------
    object
        The ``result`` of the reply.

    Raises
    ------
    ViewerNotRunning
        Raised if no viewer is listening on the port.
    :class:`~pypeit.PypeItError`
        Raised if the viewer rejects the request or does not answer.
    """
    _port = get_port() if port is None else port
    try:
        sock = socket.create_connection(('127.0.0.1', _port), timeout=1.)
    except OSError as e:
        raise ViewerNotRunning(f'No PypeIt viewer is listening on port {_port}.') from e
    with sock:
        sock.settimeout(timeout)
        try:
            sock.sendall((json.dumps(message) + '\n').encode())
            reply = b''
            while not reply.endswith(b'\n'):
                chunk = sock.recv(65536)
                if len(chunk) == 0:
                    break
                reply += chunk
        except OSError as e:
            # Includes timeouts
            raise PypeItError(
                f'The PypeIt viewer on port {_port} is not responding ({e}).  If it is stuck, '
                'close it and try again.'
            ) from e
    try:
        reply = json.loads(reply.decode())
    except json.JSONDecodeError as e:
        raise PypeItError(
            f'Unexpected reply from port {_port}; is another program using it?  Set '
            'PYPEIT_GINGA_PORT to use a different port.'
        ) from e
    if not reply.get('ok', False):
        raise PypeItError(f'The PypeIt viewer rejected the request: {reply.get("error")}')
    return reply.get('result')


def ping(port=None):
    """
    Check if a PypeIt viewer is listening.

    Parameters
    ----------
    port : :obj:`int`, optional
        Port of the viewer.  If None, use :func:`get_port`.

    Returns
    -------
    :obj:`dict`
        The viewer's reply (with its PypeIt ``version`` and process ``pid``),
        or None if no viewer is listening.
    """
    try:
        return request(dict(method='ping'), port=port, timeout=5.)
    except ViewerNotRunning:
        return None


def spawn_viewer(port=None):
    """
    Start a PypeIt viewer in a new process that keeps running after the
    calling process exits.

    This runs ``pypeit_ginga``, using the python interpreter of the calling
    process.  The output of the viewer goes to the terminal of the calling
    process.

    Parameters
    ----------
    port : :obj:`int`, optional
        Port for the viewer.  If None, use :func:`get_port`.
    """
    _port = get_port() if port is None else port
    cmd = [sys.executable, '-c', 'from pypeit.scripts.ginga import PypeItGinga; '
                                 'PypeItGinga.entry_point()', '--port', str(_port)]
    try:
        subprocess.Popen(cmd, stdin=subprocess.DEVNULL, start_new_session=True)
    except OSError as e:
        raise PypeItError(f'Could not start the PypeIt viewer: {e}') from e


def connect(port=None, start=True, start_timeout=60.):
    """
    Make sure a PypeIt viewer is listening, starting one if needed.

    Parameters
    ----------
    port : :obj:`int`, optional
        Port of the viewer.  If None, use :func:`get_port`.
    start : :obj:`bool`, optional
        Start a viewer (see :func:`spawn_viewer`) if none is listening.
    start_timeout : :obj:`float`, optional
        Number of seconds to wait for a new viewer to start.

    Returns
    -------
    :obj:`dict`
        Reply of the viewer to :func:`ping`.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if no viewer is listening and none could be started.
    """
    _port = get_port() if port is None else port
    reply = ping(port=_port)
    if reply is not None:
        if reply.get('version') != __version__:
            log.warning(f'The PypeIt viewer runs PypeIt {reply.get("version")}, but this '
                        f'script is from PypeIt {__version__}.  Close the viewer to use the '
                        'same version.')
        return reply
    if not start:
        raise ViewerNotRunning(f'No PypeIt viewer is listening on port {_port}.')

    log.info('Starting the PypeIt viewer (pypeit_ginga).')
    spawn_viewer(port=_port)
    deadline = time.monotonic() + start_timeout
    while time.monotonic() < deadline:
        time.sleep(0.2)
        reply = ping(port=_port)
        if reply is not None:
            return reply
    raise PypeItError(
        f'Timed out after {start_timeout:.0f} s waiting for the PypeIt viewer to start.  You '
        'can also start it by hand with "pypeit_ginga".'
    )


def args_to_dict(args, path_args=None):
    """
    Prepare parsed command-line arguments for :func:`send_command`.

    Parameters
    ----------
    args : `argparse.Namespace`_, :obj:`dict`
        Parsed command-line arguments.  All values must be JSON serializable
        after the path arguments are converted to strings.
    path_args : :obj:`list`, optional
        Names of the arguments that are file or directory paths.  Each is
        made absolute relative to the current working directory, because the
        viewer may have a different working directory.  Arguments that are
        None are left as None.

    Returns
    -------
    :obj:`dict`
        The arguments.
    """
    _args = dict(args if isinstance(args, dict) else vars(args))
    if path_args is not None:
        for key in path_args:
            if _args.get(key) is not None:
                _args[key] = str(Path(_args[key]).absolute())
    return _args


def send_command(
    command, args, path_args=None, replace=True, timeout=120., poll_interval=0.1, port=None,
    start=True
):
    """
    Run a PypeIt display command in the PypeIt viewer and wait for it to finish.

    A viewer is started if none is running.  Warnings raised while the
    command runs are logged here, and an error in the command is raised here,
    so that both appear in the user's terminal.

    Parameters
    ----------
    command : :obj:`str`
        Name of the command; see
        :func:`pypeit.display.remote_handlers.get_handlers`.
    args : `argparse.Namespace`_, :obj:`dict`
        Command arguments; see :func:`args_to_dict`.
    path_args : :obj:`list`, optional
        Names of the arguments that are paths; see :func:`args_to_dict`.
    replace : :obj:`bool`, optional
        The command replaces what the viewer shows.  If True, the command
        also supersedes any command still running in the viewer.  If False
        (e.g., ``--no_clear``), the command runs after them.
    timeout : :obj:`float`, optional
        Number of seconds to wait for the command to finish.  If it is still
        running after this time, a warning is logged and the function returns;
        the command keeps running in the viewer.  If None, wait indefinitely
        (e.g., for a display that waits for the user).
    poll_interval : :obj:`float`, optional
        Number of seconds between status checks.
    port : :obj:`int`, optional
        Port of the viewer.  If None, use :func:`get_port`.
    start : :obj:`bool`, optional
        Start a viewer if none is running.

    Returns
    -------
    :obj:`dict`
        Last status of the job; see
        :meth:`pypeit.display.remote_jobs.RemoteJob.status`.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the command fails, or if the viewer cannot be reached.
    """
    connect(port=port, start=start)
    message = dict(method='submit', command=command,
                   args=args_to_dict(args, path_args=path_args), version=__version__,
                   replace=replace)
    status = None
    try:
        status = request(message, port=port)
        deadline = None if timeout is None else time.monotonic() + timeout
        waiting_logged = False
        while status['state'] in ('queued', 'running', 'waiting'):
            if status['state'] == 'waiting' and not waiting_logged:
                log.info('PypeIt viewer: press Continue in the viewer (or Ctrl+Return) to '
                         'continue.')
                waiting_logged = True
            if deadline is not None and time.monotonic() > deadline:
                break
            time.sleep(poll_interval)
            status = request(dict(method='status', job_id=status['id']), port=port)
    except KeyboardInterrupt:
        if status is not None:
            try:
                request(dict(method='cancel', job_id=status['id']), port=port)
            except PypeItError:
                pass
        raise
    except ViewerNotRunning as e:
        raise PypeItError('The PypeIt viewer was closed.') from e

    for warning in status['warnings']:
        log.warning(warning)
    if status['state'] == 'error':
        raise PypeItError(status['message'])
    if status['state'] == 'cancelled':
        log.warning(f'{command} was cancelled in the PypeIt viewer: {status["message"]}')
    elif status['state'] != 'done':
        log.warning(
            f'{command} is still running in the PypeIt viewer after {timeout} s; it will '
            'finish there.  Use --timeout to wait longer.'
        )
    return status
