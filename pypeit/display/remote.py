"""
Client side of the :class:`~pypeit.display.viewer.server.PypeItRemote` ginga
plugin.

The PypeIt display scripts (e.g., ``pypeit_show_2dspec``) do not display
anything themselves.  They send their parsed command-line arguments to a
long-lived PypeIt viewer (started with ``pypeit_ginga``, or automatically by
the first script that needs one), which reads the files and displays them.
The script waits until the display is done, reports any warnings or errors
from the viewer in the terminal, and returns.

Scripts and viewer talk over a local TCP port.  A viewer listens on the first
free port in :func:`get_ports`, and the scripts search the same ports for a
viewer of the same user (see :func:`find_viewer`), unless the port is set with
``--port``.  Each request is a single line of JSON, answered by a single line
of JSON:

- ``{"method": "ping"}``: check that a viewer is listening; the reply
  includes the PypeIt version it runs and its user.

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
import getpass
import json
from pathlib import Path
import socket
import subprocess
import sys
import time

from pypeit import __version__
from pypeit import log
from pypeit import PypeItError


def get_ports():
    """
    Return the local ports searched for a PypeIt viewer.

    Returns
    -------
    :obj:`range`
        The ports, in the order in which they are searched.
    """
    return range(9919, 9929)


def get_user():
    """
    Return the name of the user running this process.

    Scripts only use the viewers of the same user, because all the users of a
    computer share its local ports.

    Returns
    -------
    :obj:`str`
        The user name, or ``'unknown'`` if it cannot be determined.
    """
    try:
        return getpass.getuser()
    except (OSError, KeyError, ImportError):
        return 'unknown'


class ViewerNotRunning(PypeItError):
    """
    Raised when no PypeIt viewer is listening on the port.
    """
    pass


def request(message, port, timeout=10.):
    """
    Send one request to the PypeIt viewer and return its reply.

    Parameters
    ----------
    message : :obj:`dict`
        The request; must include the ``method``.  Must be JSON serializable.
    port : :obj:`int`
        Port of the viewer.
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
    try:
        sock = socket.create_connection(('127.0.0.1', port), timeout=1.)
    except OSError as e:
        raise ViewerNotRunning(f'No PypeIt viewer is listening on port {port}.') from e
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
                f'The PypeIt viewer on port {port} is not responding ({e}).  If it is stuck, '
                'close it and try again.'
            ) from e
    try:
        reply = json.loads(reply.decode())
    except json.JSONDecodeError as e:
        raise PypeItError(
            f'Unexpected reply from port {port}; is another program using it?  Use --port to '
            'choose a different port.'
        ) from e
    if not reply.get('ok', False):
        raise PypeItError(f'The PypeIt viewer rejected the request: {reply.get("error")}')
    return reply.get('result')


def ping(port):
    """
    Check if a PypeIt viewer is listening.

    Parameters
    ----------
    port : :obj:`int`
        Port of the viewer.

    Returns
    -------
    :obj:`dict`
        The viewer's reply (with its PypeIt ``version``, process ``pid``, and
        ``user``), or None if no viewer is listening.
    """
    try:
        return request(dict(method='ping'), port, timeout=5.)
    except ViewerNotRunning:
        return None


def find_viewer():
    """
    Find a running PypeIt viewer of this user.

    The ports returned by :func:`get_ports` are searched in order.  Ports used
    by other programs, or by the viewers of other users, are skipped.

    Returns
    -------
    :obj:`tuple`
        The port of the first viewer found (:obj:`int`) and its reply to
        :func:`ping` (:obj:`dict`).  Both are None if there is no viewer.
    """
    for port in get_ports():
        try:
            reply = ping(port)
        except PypeItError:
            # Used by another program
            continue
        if reply is not None and is_own_viewer(reply):
            return port, reply
    return None, None


def is_own_viewer(reply):
    """
    Check if a viewer belongs to the user running this process.

    Parameters
    ----------
    reply : :obj:`dict`
        Reply of the viewer to :func:`ping`.

    Returns
    -------
    :obj:`bool`
        True if the viewer belongs to this user.
    """
    return isinstance(reply, dict) and reply.get('user') == get_user()


def open_server(port=None):
    """
    Open the socket on which the PypeIt viewer listens.

    Parameters
    ----------
    port : :obj:`int`, optional
        Local port to listen on.  If None, use the first free port in
        :func:`get_ports`.

    Returns
    -------
    :class:`socket.socket`
        The listening socket.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if ``port`` is already used or, if ``port`` is None, if this
        user already runs a PypeIt viewer or no port is free.
    """
    if port is None:
        running, reply = find_viewer()
        if running is not None:
            raise PypeItError(
                f'A PypeIt viewer (process {reply.get("pid")}) is already running '
                f'on port {running}.  Use --port to open another one.'
            )
    ports = get_ports() if port is None else [port]
    for _port in ports:
        server = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        # NOTE: Allow binding to the port as soon as a previous viewer has
        # closed it (i.e., while the closed connection is in the TIME_WAIT
        # state).  On Linux and macOS, this does not allow two viewers to
        # listen on the same port.
        if sys.platform != 'win32':
            server.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            server.bind(('127.0.0.1', _port))
            server.listen(16)
            return server
        except OSError:
            server.close()
        # The port is used, possibly by a viewer of this user that started
        # since the search above
        try:
            reply = ping(_port)
        except PypeItError:
            continue
        if reply is not None and is_own_viewer(reply):
            raise PypeItError(
                f'A PypeIt viewer (process {reply.get("pid")}) is already running '
                f'on port {_port}.  Use --port to open another one.'
            )
    if port is None:
        raise PypeItError(
            f'Ports {ports[0]} to {ports[-1]} are all used by other programs; use '
            '--port to choose another port.'
        )
    raise PypeItError(
        f'Port {port} is used by another program (or user); use --port to choose '
        'another port.'
    )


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
        Port for the viewer.  If None, the viewer uses the first free port in
        :func:`get_ports`.
    """
    cmd = [
        sys.executable, '-c',
        'from pypeit.scripts.ginga import PypeItGinga; '
        'PypeItGinga.entry_point()'
    ]
    if port is not None:
        cmd += ['--port', str(port)]
    try:
        subprocess.Popen(cmd, stdin=subprocess.DEVNULL, start_new_session=True)
    except OSError as e:
        raise PypeItError(f'Could not start the PypeIt viewer: {e}') from e


def connect(port=None, start=True, start_timeout=60., while_waiting=None):
    """
    Make sure a PypeIt viewer is listening, starting one if needed.

    Parameters
    ----------
    port : :obj:`int`, optional
        Port of the viewer.  If None, use the first viewer found by
        :func:`find_viewer`.
    start : :obj:`bool`, optional
        Start a viewer (see :func:`spawn_viewer`) if none is listening.
    start_timeout : :obj:`float`, optional
        Number of seconds to wait for a new viewer to start.
    while_waiting : callable, optional
        Function, called without arguments, to run repeatedly while a new
        viewer starts, e.g. to keep a GUI responsive.

    Returns
    -------
    :obj:`int`
        Port of the viewer.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if no viewer is listening and none could be started, or if
        ``port`` is used by the viewer of another user.
    """
    _port, reply = find_viewer() if port is None else (port, ping(port))
    if reply is not None:
        if not is_own_viewer(reply):
            raise PypeItError(
                f'The PypeIt viewer on port {_port} belongs to another user; use '
                'a different --port.'
            )
        if reply.get('version') != __version__:
            log.warning(
                f'The PypeIt viewer runs PypeIt {reply.get("version")}, but this '
                f'script is from PypeIt {__version__}.  Close the viewer to use the '
                'same version.'
            )
        return _port
    if not start:
        raise ViewerNotRunning(
            'No PypeIt viewer is running.' if port is None
            else f'No PypeIt viewer is listening on port {port}.'
        )

    log.info('Starting the PypeIt viewer (pypeit_ginga).')
    spawn_viewer(port=port)
    deadline = time.monotonic() + start_timeout
    while time.monotonic() < deadline:
        time.sleep(0.1)
        if while_waiting is not None:
            while_waiting()
        try:
            _port, reply = find_viewer() if port is None else (port, ping(port))
        except PypeItError:
            # The new viewer has opened the port, but does not answer yet
            continue
        if reply is not None:
            return _port
    raise PypeItError(
        f'Timed out after {start_timeout:.0f} s waiting for the PypeIt viewer to start.  You '
        'can also start it by hand with "pypeit_ginga".'
    )


def args_to_dict(args, path_args=None):
    """
    Prepare parsed command-line arguments for :func:`send_command`.

    Parameters
    ----------
    args : :class:`argparse.Namespace`, :obj:`dict`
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
    start=True, on_waiting=None
):
    """
    Run a PypeIt display command in the PypeIt viewer and wait for it to
    finish.

    A viewer is started if none is running.  Warnings raised while the
    command runs are logged here, and an error in the command is raised here,
    so that both appear in the user's terminal.

    Parameters
    ----------
    command : :obj:`str`
        Name of the command; see
        :func:`pypeit.display.views.get_handlers`.
    args : :class:`argparse.Namespace`, :obj:`dict`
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
        Port of the viewer.  If None, use the first viewer found by
        :func:`find_viewer`.
    start : :obj:`bool`, optional
        Start a viewer if none is running.
    on_waiting : callable, optional
        Function, called without arguments, to run once when the display is
        done and starts waiting for the user.  Not called if the command does
        not wait for the user.

    Returns
    -------
    :obj:`dict`
        Last status of the job; see
        :meth:`pypeit.display.viewer.jobs.RemoteJob.status`.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the command fails, or if the viewer cannot be reached.
    """
    _port = connect(port=port, start=start)
    message = dict(
        method='submit', command=command, args=args_to_dict(args, path_args=path_args),
        version=__version__, replace=replace
    )
    status = None
    try:
        status = request(message, _port)
        deadline = None if timeout is None else time.monotonic() + timeout
        waiting_logged = False
        while status['state'] in ('queued', 'running', 'waiting'):
            if status['state'] == 'waiting' and not waiting_logged:
                log.info(
                    'PypeIt viewer: press Continue in the viewer (or Ctrl+Return) to '
                    'continue.'
                )
                waiting_logged = True
                if on_waiting is not None:
                    on_waiting()
            if deadline is not None and time.monotonic() > deadline:
                break
            time.sleep(poll_interval)
            status = request(dict(method='status', job_id=status['id']), _port)
    except KeyboardInterrupt:
        if status is not None:
            try:
                request(dict(method='cancel', job_id=status['id']), _port)
            except PypeItError:
                pass
            else:
                log.warning(f'{command} was canceled by the user (Ctrl-C).')
        raise
    except ViewerNotRunning as e:
        raise PypeItError('The PypeIt viewer was closed.') from e

    for warning in status['warnings']:
        log.warning(warning)
    if status['state'] == 'error':
        raise PypeItError(status['message'])
    if status['state'] == 'canceled':
        log.warning(f'{command} was canceled in the PypeIt viewer: {status["message"]}')
    elif status['state'] != 'done':
        log.warning(
            f'{command} is still running in the PypeIt viewer after {timeout} s; it will '
            'finish there.  Use --timeout to wait longer.'
        )
    return status
