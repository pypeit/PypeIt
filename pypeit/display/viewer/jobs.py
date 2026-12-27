"""
Job handling for the :class:`~pypeit.display.viewer.server.PypeItRemote` ginga
plugin.

This module holds the logic that queues and runs PypeIt display commands on
ginga worker threads.  It is kept separate from the plugin class so that it
does not import ginga's widget toolkit and can be tested without a GUI.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import argparse
import logging
import threading

from pypeit import __version__
from pypeit import log
from pypeit import PypeItError


class JobCanceled(Exception):
    """
    Raised inside a command handler when its job has been canceled.
    """
    pass


class RemoteJob:
    """
    State of a single command submitted to :class:`PypeItRemote`.

    A job moves through the states ``'queued'``, ``'running'`` and then one of
    ``'done'``, ``'error'`` or ``'canceled'``.  A job that pauses PypeIt until
    the user presses **Continue** in the viewer (see :meth:`wait_for_user`)
    is ``'waiting'`` between ``'running'`` and ``'done'``.

    Parameters
    ----------
    job_id : :obj:`int`
        Unique ID of the job.
    command : :obj:`str`
        Name of the command to run.
    args : :class:`argparse.Namespace`
        Parsed command-line arguments passed to the command handler.
    """
    finished_states = ('done', 'error', 'canceled')
    """
    States of a job that is no longer running.
    """

    def __init__(self, job_id, command, args):
        self.id = job_id
        self.command = command
        self.args = args
        self.state = 'queued'
        self.message = ''
        self.notify = False
        self.warnings = []
        self.cancel_message = ''
        self._cancel_event = threading.Event()
        self._lock = threading.Lock()

    @property
    def canceled(self):
        """
        True if the job has been asked to stop.
        """
        return self._cancel_event.is_set()

    @property
    def finished(self):
        """
        True if the job is no longer queued or running.
        """
        return self.state in self.finished_states

    def cancel(self, message='Canceled.'):
        """
        Ask the job to stop.

        Cancellation is cooperative: a running handler stops the next time it
        calls :meth:`check_cancel`.

        Parameters
        ----------
        message : :obj:`str`, optional
            Why the job is canceled; reported as the message of the canceled
            job.  If the job is canceled more than once, the first reason is
            kept.
        """
        with self._lock:
            if self.canceled:
                return
            self.cancel_message = str(message)
            self._cancel_event.set()

    def set_canceled(self):
        """
        Set the state to ``'canceled'``, with the reason given to
        :meth:`cancel`.
        """
        self.set_state('canceled', message=self.cancel_message)

    def check_cancel(self):
        """
        Raise :class:`JobCanceled` if the job has been asked to stop.

        Command handlers call this between steps, e.g., before displaying each
        channel.
        """
        if self.canceled:
            raise JobCanceled(f'Command {self.command} (job {self.id}) was canceled.')

    def wait_for_user(self, message=''):
        """
        Keep the job unfinished, in the ``'waiting'`` state, after its handler
        returns, until the user presses **Continue** in the viewer.

        The script that submitted the job waits until then; see
        :meth:`JobManager.continue_waiting`.

        Parameters
        ----------
        message : :obj:`str`, optional
            What the user is asked to check.
        """
        self.set_state('waiting', message=message)

    def warn(self, message):
        """
        Record a warning to report to the script that submitted the job.

        Parameters
        ----------
        message : :obj:`str`
            Warning message.
        """
        with self._lock:
            self.warnings.append(str(message))

    def set_state(self, state, message=''):
        """
        Set the state of the job.

        Parameters
        ----------
        state : :obj:`str`
            New state.
        message : :obj:`str`, optional
            Message describing the state, e.g. an error message.
        """
        with self._lock:
            self.state = state
            self.message = str(message)

    def status(self):
        """
        Return the job status in a form that can be sent as JSON.

        Returns
        -------
        :obj:`dict`
            Dictionary with the job ``id``, ``command``, ``state``,
            ``message`` and ``warnings``.
        """
        with self._lock:
            return dict(
                id=self.id, command=self.command, state=self.state, message=self.message,
                warnings=list(self.warnings)
            )


class _JobLogHandler(logging.Handler):
    """
    Collect the warnings logged by the thread running a job.

    Parameters
    ----------
    job : :class:`RemoteJob`
        Job that receives the warnings.
    thread_id : :obj:`int`
        Identifier of the thread running the job; records logged by other
        threads are ignored.
    """
    def __init__(self, job, thread_id):
        super().__init__(level=logging.WARNING)
        self.job = job
        self.thread_id = thread_id

    def emit(self, record):
        """
        Add a log record to the job warnings if it came from the job thread.

        Parameters
        ----------
        record : :class:`logging.LogRecord`
            The record to handle.
        """
        if record.thread == self.thread_id:
            self.job.warn(record.getMessage())


class JobManager:
    """
    Queue and run PypeIt display commands on ginga worker threads.

    This holds all of the logic of :class:`PypeItRemote`, separated from the
    plugin so that it can be tested without a ginga GUI.

    Jobs run one at a time, in the order they were submitted.  A job that
    replaces the display (i.e., one submitted with ``replace=True``)
    cancels all earlier jobs that are not finished ("last command wins"); a
    job that adds to the display (e.g., ``--no_clear``) waits for them.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.  Only ``nongui_do`` is used
        directly; it is also passed to the command handlers.
    handlers : :obj:`dict`
        Command handlers, keyed by command name.  Each handler is called as
        ``handler(fv, args, job)``; see
        :func:`pypeit.display.views.get_handlers`.
    logger : :class:`logging.Logger`, optional
        Logger for errors.  If None, the PypeIt logger is used.
    max_jobs : :obj:`int`, optional
        Maximum number of jobs to keep.  The oldest finished jobs are
        forgotten beyond this number.
    """
    def __init__(self, fv, handlers, logger=None, max_jobs=20):
        self.fv = fv
        self.handlers = handlers
        self.logger = log if logger is None else logger
        self.max_jobs = max_jobs
        self.jobs = {}
        self._next_id = 1
        self._lock = threading.Lock()
        self._run_lock = threading.Lock()
        #: Function called (on the thread that changed it) with the list of
        #: messages of the jobs waiting for the user whenever that list may
        #: have changed; see :meth:`continue_waiting`.
        self.waiting_callback = None

    def submit(self, command, args, version, notify=False, replace=True):
        """
        Queue a command and return at once.

        Parameters
        ----------
        command : :obj:`str`
            Name of the command to run.
        args : :obj:`dict`
            Parsed command-line arguments, as decoded from JSON.
        version : :obj:`str`
            PypeIt version of the script submitting the command.
        notify : :obj:`bool`, optional
            Show an error in the ginga viewer if the command fails.  Used for
            commands submitted from inside ginga, e.g. by a view plugin,
            where there is no terminal to report the error.
        replace : :obj:`bool`, optional
            The command replaces what the viewer shows, so any job that is
            still queued, running or waiting is canceled.  If False, the job
            runs after the earlier jobs.

        Returns
        -------
        :obj:`dict`
            Status of the new job; see :meth:`RemoteJob.status`.  If the
            command is unknown or the arguments cannot be decoded, the state
            is ``'error'``.
        """
        with self._lock:
            job_id = self._next_id
            self._next_id += 1
            canceled = []
            if replace:
                for job in self.jobs.values():
                    if not job.finished:
                        job.cancel(message='Superseded by a newer command.')
                        canceled.append(job)
        # Jobs waiting for the user have already run; cancelling them ends
        # the wait.
        for job in canceled:
            if job.state == 'waiting':
                job.set_canceled()
        if len(canceled) > 0:
            self._waiting_changed()

        try:
            _args = argparse.Namespace(**args)
        except TypeError as e:
            job = RemoteJob(job_id, command, None)
            job.set_state('error', message=f'Could not decode the arguments for {command}: {e}')
            return self._add_job(job).status()
        args = _args

        job = self._add_job(RemoteJob(job_id, command, args))
        job.notify = notify
        if version != __version__:
            job.warn(
                f'Ginga is running PypeIt {__version__}, but the script is from PypeIt '
                f'{version}.  Restart ginga to use the same version.'
            )
        if command not in self.handlers:
            job.set_state(
                'error',
                message=f'Unknown command: {command}.  Available commands are: '
                        f'{", ".join(sorted(self.handlers.keys()))}.'
            )
            return job.status()

        self.fv.nongui_do(self.run_job, job)
        return job.status()

    def _add_job(self, job):
        """
        Add a job to the table, forgetting the oldest finished jobs if needed.

        Parameters
        ----------
        job : :class:`RemoteJob`
            Job to add.

        Returns
        -------
        :class:`RemoteJob`
            The job that was added.
        """
        with self._lock:
            self.jobs[job.id] = job
            finished = [j.id for j in self.jobs.values() if j.finished and j.id != job.id]
            nremove = len(self.jobs) - self.max_jobs
            for job_id in finished[:max(nremove, 0)]:
                del self.jobs[job_id]
        return job

    def run_job(self, job):
        """
        Run a job's command handler.

        This is called on a ginga worker thread.  Jobs run one at a time; a
        job that is canceled while it waits for the previous one is not run.

        Parameters
        ----------
        job : :class:`RemoteJob`
            Job to run.
        """
        with self._run_lock:
            if job.canceled:
                job.set_canceled()
                return
            job.set_state('running')
            log_handler = _JobLogHandler(job, threading.get_ident())
            log.addHandler(log_handler)
            try:
                self.handlers[job.command](self.fv, job.args, job)
            except JobCanceled:
                job.set_canceled()
            except PypeItError as e:
                job.set_state('error', message=str(e))
            except Exception as e:
                self.logger.error(f'Error running {job.command}: {e}', exc_info=True)
                job.set_state('error', message=f'{type(e).__name__}: {e}')
            else:
                if job.state == 'waiting':
                    # The handler asked the user to check the display; the
                    # job is done when the user presses Continue (or it is
                    # canceled by a newer command).
                    if job.canceled:
                        job.set_canceled()
                    self._waiting_changed()
                else:
                    job.set_state('done')
            finally:
                log.removeHandler(log_handler)
            if job.notify and job.state == 'error':
                self.fv.gui_do(self.fv.show_error, f'{job.command} failed: {job.message}')

    def waiting_jobs(self):
        """
        Return the jobs waiting for the user to press **Continue**.

        Returns
        -------
        :obj:`list`
            The :class:`RemoteJob` objects in the ``'waiting'`` state.
        """
        with self._lock:
            return [job for job in self.jobs.values() if job.state == 'waiting']

    def continue_waiting(self):
        """
        Finish all jobs that are waiting for the user.

        Called when the user presses **Continue** in the viewer; the scripts
        that submitted the jobs then continue.

        Returns
        -------
        :obj:`int`
            The number of jobs that were waiting.
        """
        jobs = self.waiting_jobs()
        for job in jobs:
            job.set_state('done')
        if len(jobs) > 0:
            self._waiting_changed()
        return len(jobs)

    def cancel_all(self, message='The viewer was closed.'):
        """
        Cancel all unfinished jobs, e.g. because the viewer is closing.

        Parameters
        ----------
        message : :obj:`str`, optional
            Message reported to the scripts that submitted the jobs.
        """
        with self._lock:
            jobs = [job for job in self.jobs.values() if not job.finished]
        for job in jobs:
            job.cancel(message=message)
            if job.state in ('queued', 'waiting'):
                job.set_canceled()
        self._waiting_changed()

    def _waiting_changed(self):
        """
        Report the messages of the waiting jobs to :attr:`waiting_callback`.
        """
        if self.waiting_callback is not None:
            self.waiting_callback([job.message for job in self.waiting_jobs()])

    def status(self, job_id):
        """
        Return the status of a job.

        Parameters
        ----------
        job_id : :obj:`int`
            ID of the job.

        Returns
        -------
        :obj:`dict`
            Status of the job; see :meth:`RemoteJob.status`.  If the job is
            not known, the state is ``'error'``.
        """
        with self._lock:
            job = self.jobs.get(job_id)
        if job is None:
            return dict(
                id=job_id, command='', state='error', message=f'Unknown job ID: {job_id}.',
                warnings=[]
            )
        return job.status()

    def cancel(self, job_id):
        """
        Ask a job to stop, because the user interrupted the script that
        submitted it.

        Parameters
        ----------
        job_id : :obj:`int`
            ID of the job.

        Returns
        -------
        :obj:`dict`
            Status of the job; see :meth:`status`.
        """
        with self._lock:
            job = self.jobs.get(job_id)
        if job is not None:
            job.cancel(message='Canceled by the user (Ctrl-C).')
            if job.state == 'waiting':
                job.set_canceled()
                self._waiting_changed()
        return self.status(job_id)
