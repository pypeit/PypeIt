"""
PypeItRemote is a hidden ginga global plugin that runs PypeIt display commands
inside the PypeIt viewer.

Plugin Type: Global
===================

PypeItRemote has no user interface.  It is started by the PypeIt viewer
(``pypeit_ginga``; see :func:`pypeit.display.viewer.app.run_server`), which hands
it the local port the PypeIt display scripts (e.g., ``pypeit_show_2dspec``)
connect to.

Usage
-----

A script sends a command name and its parsed command-line arguments (see
:mod:`pypeit.display.remote` for the protocol), which are queued with
:meth:`PypeItRemote.submit`; the request returns at once with a job ID.  The
command then runs on a ginga worker thread, so the viewer stays responsive
while files are read.  The script polls :meth:`PypeItRemote.status` until the
job is done and reports any warnings or errors in the terminal.

Commands run one at a time.  A command that replaces the display cancels any
command that is still queued, running or waiting ("last command wins"); a
command that adds to the display (``--no_clear``) runs after them.

The commands that can be run are defined in
:func:`pypeit.display.views.get_handlers`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import json
import os
import socket
import threading

from ginga import GingaPlugin

from pypeit import __version__
from pypeit.display import remote
from pypeit.display import views
from pypeit.display.viewer.jobs import JobManager

__all__ = ['PypeItRemote']


class PypeItRemote(GingaPlugin.GlobalPlugin):
    """
    Hidden ginga global plugin that runs PypeIt display commands.

    The public methods are called by the requests received on the port
    passed to :meth:`serve`; see :mod:`pypeit.display.remote` for the client
    side.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    """
    def __init__(self, fv):
        super().__init__(fv)
        self.jobs = JobManager(fv, views.get_handlers(), logger=self.logger)
        #: What each display command showed; see
        #: :class:`~pypeit.display.viewer.state.ViewState`
        self.views = []
        self._server = None
        self._thread = None
        self._stop = threading.Event()

    def ping(self):
        """
        Return information about the viewer.

        Returns
        -------
        :obj:`dict`
            The PypeIt ``version``, the process ID (``pid``), and the ``user``
            of the viewer.
        """
        return dict(version=__version__, pid=os.getpid(), user=remote.get_user())

    def submit(self, command, args, version, notify=False, replace=True):
        """
        Queue a command; see
        :meth:`~pypeit.display.viewer.jobs.JobManager.submit`.
        """
        return self.jobs.submit(command, args, version, notify=notify, replace=replace)

    def status(self, job_id):
        """
        Return the status of a job; see
        :meth:`~pypeit.display.viewer.jobs.JobManager.status`.
        """
        return self.jobs.status(job_id)

    def cancel(self, job_id):
        """
        Ask a job to stop; see
        :meth:`~pypeit.display.viewer.jobs.JobManager.cancel`.
        """
        return self.jobs.cancel(job_id)

    # ------------------------------------------------------------------
    # Requests from the PypeIt scripts

    def serve(self, server):
        """
        Accept requests from the PypeIt scripts on a listening socket.

        Requests are handled on a separate thread; see
        :mod:`pypeit.display.remote` for the protocol.

        Parameters
        ----------
        server : :class:`socket.socket`
            A socket bound to a local port and listening.
        """
        if self._thread is not None:
            raise ValueError('PypeItRemote is already serving requests.')
        self._server = server
        self._server.settimeout(0.5)
        self._stop.clear()
        self._thread = threading.Thread(target=self._serve, name='PypeItRemote', daemon=True)
        self._thread.start()

    def _serve(self):
        """
        Accept and handle requests until :meth:`stop_serving` is called.
        """
        while not self._stop.is_set():
            try:
                conn, _ = self._server.accept()
            except socket.timeout:
                continue
            except OSError:
                # The socket was closed
                return
            with conn:
                conn.settimeout(5.)
                try:
                    self._handle(conn)
                except Exception as e:
                    self.logger.error(f'Error handling a request: {e}', exc_info=True)

    def _handle(self, conn):
        """
        Read one request from a connection and send the reply.

        Parameters
        ----------
        conn : :class:`socket.socket`
            The connection.
        """
        buf = b''
        while not buf.endswith(b'\n'):
            chunk = conn.recv(65536)
            if len(chunk) == 0:
                break
            buf += chunk
        if len(buf) == 0:
            return
        try:
            reply = dict(ok=True, result=self.dispatch(json.loads(buf.decode())))
        except Exception as e:
            reply = dict(ok=False, error=f'{type(e).__name__}: {e}')
        conn.sendall((json.dumps(reply) + '\n').encode())

    def dispatch(self, message):
        """
        Execute a request.

        Parameters
        ----------
        message : :obj:`dict`
            The decoded request; see :mod:`pypeit.display.remote`.

        Returns
        -------
        object
            The result to send back.

        Raises
        ------
        ValueError
            Raised if the request is not understood.
        """
        method = message.get('method')
        if method == 'ping':
            return self.ping()
        if method == 'submit':
            return self.submit(
                message['command'], message['args'], message['version'],
                replace=message.get('replace', True)
            )
        if method == 'status':
            return self.status(int(message['job_id']))
        if method == 'cancel':
            return self.cancel(int(message['job_id']))
        raise ValueError(f'Unknown request: {method}')

    def stop_serving(self):
        """
        Stop accepting requests and cancel the unfinished jobs.
        """
        self._stop.set()
        if self._server is not None:
            self._server.close()
            self._server = None
        if self._thread is not None:
            self._thread.join(timeout=2.)
            self._thread = None
        self.jobs.cancel_all()

    def stop(self):
        """
        Called when the plugin is stopped.
        """
        self.stop_serving()

    def __str__(self):
        """
        Return the name used by ginga for the plugin.
        """
        return 'pypeitremote'
