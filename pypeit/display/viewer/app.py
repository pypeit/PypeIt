"""
The PypeIt ginga viewer.

PypeIt shows everything in a single, long-lived ginga reference viewer, the
*PypeIt viewer*.  It runs in its own process, started by hand with
``pypeit_ginga`` or automatically by the first PypeIt script that needs it
(see :func:`run_server`), and keeps running until its window is closed.

The PypeIt scripts (e.g., ``pypeit_show_2dspec``) and the debugging displays
of the reduction code do not display anything themselves: they send a small
request to the viewer on a local port (see :mod:`pypeit.display.remote`),
which reads the files and shows them.  Requests are handled by the hidden
``PypeItRemote`` plugin (:mod:`pypeit.display.viewer.server`).

Debugging displays pause the reduction until the user presses **Continue**
(at the bottom right of the window) or Ctrl+Return (Cmd+Return on macOS) in
the viewer.

The viewer can also be created in the calling process with :func:`get_viewer`
(e.g., in tests); the display functions in :mod:`pypeit.display.display`
then draw in that viewer directly.

.. include:: ../include/links.rst
"""
import argparse
import atexit
import contextlib
import sys
import threading
import time
from pathlib import Path

from ginga.gw import Widgets
from ginga.qtw.QtHelp import QtCore, QShortcut
from ginga.rv.main import ReferenceViewer, default_layout, plugins
from qtpy import QtWidgets
from qtpy.QtGui import QGuiApplication, QKeySequence

from pypeit import log
from pypeit import PypeItError
from pypeit.display import display
from pypeit.display import pypeit_plugin_specs
from pypeit.display.viewer.shell import GingaShellViewer


def get_ginga_home():
    """
    Return the directory with the ginga preferences used by PypeIt's viewer.

    PypeIt's viewer keeps its own ginga preferences, separate from those of a
    standalone ginga (in ``~/.ginga``).

    Returns
    -------
    :class:`pathlib.Path`
        Directory with the ginga preferences, ``~/.pypeit/ginga``.
    """
    return Path.home() / '.pypeit' / 'ginga'


class _ExistingApplication(QtWidgets.QApplication):
    """
    Stand-in for ``QApplication`` that returns the existing instance instead of
    creating a new one; see :func:`_reuse_qapplication`.
    """
    def __new__(cls, *args, **kwargs):
        """
        Return the existing Qt application.
        """
        return QtWidgets.QApplication.instance()


@contextlib.contextmanager
def _reuse_qapplication():
    """
    Make ginga reuse an existing Qt application, if there is one.

    ginga always instantiates a new ``QApplication``, but Qt only allows one
    per process.  If a Qt application already exists (e.g., in a Qt program,
    or in tests that use ``pytest-qt``), this temporarily replaces the
    ``QApplication`` class with a subclass that returns the existing instance,
    while the viewer is being built.
    """
    if QtWidgets.QApplication.instance() is None:
        yield
        return
    real = QtWidgets.QApplication
    QtWidgets.QApplication = _ExistingApplication
    try:
        yield
    finally:
        QtWidgets.QApplication = real


class _ReferenceViewer(ReferenceViewer):
    """
    The ginga reference viewer, with the changes needed by PypeIt.
    """
    def setup(self):
        """
        Set up the viewer without ginga's HTTP server, which is not needed.
        """
        self.settings.set(http_server=False)
        return super().setup()

    def process_args(self, args):
        """
        Process the ginga options, and never show ginga's splash (banner)
        dialog, which the user must close before using the viewer.
        """
        # NOTE: ginga (at least up to 7.6.0) sets showBanner to the value of
        # its --nosplash option, i.e., --nosplash *shows* the banner.  Set it
        # here, after the options are applied.
        self.settings.set(showBanner=False)
        return super().process_args(args)

    def run(self):
        """
        Do not enter ginga's own (blocking) event loop or call ``sys.exit``
        when it ends; PypeIt drives the loop.
        """
        pass


def get_viewer():
    """
    Return the PypeIt viewer of this process, creating it if necessary.

    Returns
    -------
    :class:`PypeItViewer`
        The viewer.
    """
    if not display.viewer_exists():
        display.set_viewer(PypeItViewer())
    return display.current_viewer()


def run_server(sock):
    """
    Run the PypeIt viewer and serve the requests of the PypeIt scripts until
    its window is closed.

    This is what ``pypeit_ginga`` runs.

    Parameters
    ----------
    sock : :class:`socket.socket`
        The socket on which the viewer listens; see
        :func:`~pypeit.display.remote.open_server`.
    """
    viewer = PypeItViewer(standalone=True)
    display.set_viewer(viewer)
    try:
        plugin = viewer.get_global_plugin('PypeItRemote')
        plugin.jobs.waiting_callback = viewer.set_waiting
        plugin.serve(sock)
        log.info(f'PypeIt viewer listening on port {sock.getsockname()[1]}.')
        viewer.run_forever()
    finally:
        viewer.shutdown()


def run_window(start, title=None):
    """
    Run a PypeIt viewer of its own in this process until its window is
    closed, without serving the requests of the PypeIt scripts.

    The viewer does not listen on the port of the PypeIt viewer (see
    :func:`run_server`), so the display scripts never use it.  This is what
    ``pypeit_qlview`` runs.

    Parameters
    ----------
    start : callable
        Function called with the viewer, once it is built, to set up what it
        shows (e.g., :func:`launch_qlview`).
    title : :obj:`str`, optional
        Title of the window.  If None, the default title is used.
    """
    viewer = PypeItViewer(standalone=True)
    display.set_viewer(viewer)
    try:
        if title is not None:
            viewer.title = title
            viewer._set_title()
        start(viewer)
        viewer.run_forever()
    finally:
        viewer.shutdown()


def launch_qlview(viewer=None):
    """
    Open the PypeIt quicklook viewer (QLView) in the PypeIt ginga viewer.

    Opens the QLView local plugin on a dedicated ``"QuickLook"`` channel.
    QLView is self-contained: it provides its own raw-data and
    calibration file browsers and drives the ``pypeit_ql`` reduction
    pipeline from within the viewer.  If QLView is already open in the
    viewer, its channel is brought to the front.

    Configuration (initial paths, instrument, reduction backend, file
    filters, etc.) is read from ``~/.pypeit/quicklook.cfg`` at plugin start-up.
    See ``pypeit_qlview --help`` and the QLView plugin documentation for
    details.

    Must be called on the GUI thread of the viewer; ``pypeit_qlview`` calls
    it in a viewer of its own (see :func:`run_window`).

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`, optional
        Viewer to use.  If None, use the PypeIt viewer of this process (see
        :func:`get_viewer`).
    """
    if viewer is None:
        viewer = get_viewer()
    shell = viewer.shell

    chname, plname = "QuickLook", "QLView"
    channel = viewer.channel(chname)
    if not channel.opmon.is_active(plname):
        shell.start_local_plugin(chname, plname)
    shell.change_channel(chname)


class PypeItViewer(GingaShellViewer):
    """
    The PypeIt ginga reference viewer, running in this process.

    Do not instantiate this class directly; use :func:`get_viewer` or
    :func:`run_server`.

    The ginga event loop runs while :meth:`show` waits for the user, while
    :meth:`run_forever` serves requests, and briefly while displays are
    being constructed.

    Parameters
    ----------
    standalone : :obj:`bool`, optional
        The viewer runs in its own process until its window is closed (see
        :func:`run_server` and :func:`run_window`); closing its window ends
        the process.  Otherwise, closing the window only hides it.
    """

    def __init__(self, standalone=False):
        self.standalone = standalone
        self.closed = False
        self._continue = False
        self._quit = False
        # Messages of the displays sent by other processes that wait for the
        # user, and of the display waiting in show()
        self._waiting = []
        self._message = None

        t = time.perf_counter()
        basedir = get_ginga_home()
        basedir.mkdir(parents=True, exist_ok=True)
        self.rv = _ReferenceViewer(
            layout=default_layout, plugins=plugins, appname='ginga', basedir=str(basedir),
            channels=[]
        )
        # The remote-control, SAMP, and Catalogs plugins are not needed
        self.rv.add_default_plugins(except_global=['RC', 'SAMP'], except_local=['Catalogs'])
        for spec in pypeit_plugin_specs():
            self.rv.add_plugin_spec(spec)
        parser = argparse.ArgumentParser()
        self.rv.add_default_options(parser)
        with _reuse_qapplication():
            self.rv.main(parser.parse_args([f'--basedir={basedir}']), [])

        super().__init__(self.rv.ginga_shell)
        self._set_title()
        self._ignore_operations_width()
        self._set_panel_sizing()
        # PypeIt drives the event loop from this thread
        self.shell.gui_thread_id = threading.get_ident()

        # Closing the window ends the process (standalone), or only hides the window and
        # returns control to the caller.
        for win in self.shell.ds.toplevels:
            win.clear_callback('close')
            win.add_callback('close', self._window_close_cb)
        self._add_align_button()
        self._add_continue_button()

        self._update(duration=0.2)
        log.info(f'Started the ginga viewer in {time.perf_counter() - t:.1f} s')
        # NOTE: The ginga threads are not daemon threads, and python waits for
        # all such threads to finish *before* calling the functions registered
        # with atexit.  Use the (private) threading hook, which is called
        # before waiting for the threads, so that the viewer is shut down and
        # the program can exit.
        if hasattr(threading, '_register_atexit'):
            threading._register_atexit(self._atexit)
        else:
            atexit.register(self._atexit)

    # ------------------------------------------------------------------
    # Event loop

    def _update(self, duration=0.):
        """
        Process pending GUI events for (at least) the given duration.
        """
        tstart = time.perf_counter()
        while True:
            self.shell.update_pending(timeout=0.001)
            if time.perf_counter() - tstart >= duration:
                break

    def _wait_for_plugin(self, name):
        """
        Process GUI events until a global plugin has started.
        """
        tstart = time.perf_counter()
        while not self.shell.gpmon.is_active(name):
            self.shell.update_pending(timeout=0.001)
            if time.perf_counter() - tstart > 10.:
                raise PypeItError(f'Timeout starting ginga plugin {name}.')

    def _ignore_operations_width(self):
        """
        Keep the labels in ginga's Operations bar from widening the window.

        The Operations bar shows a label for each running local plugin (e.g.,
        one ``Spec1dView`` per spectrum shown by ``pypeit_show_1dspec``), named
        after its channel.  Qt widens the window to fit all of the labels, so a
        few channels with long names push the window beyond the screen.  This
        makes Qt ignore their width; labels that do not fit are clipped.
        """
        try:
            optray = self.shell.gpmon.get_plugin('Operations').w.optray.get_widget()
        except (KeyError, AttributeError):
            return
        policy = optray.sizePolicy()
        policy.setHorizontalPolicy(QtWidgets.QSizePolicy.Policy.Ignored)
        optray.setSizePolicy(policy)

    def _set_panel_sizing(self):
        """
        Give the images as much of the window width as possible.

        - The user can make the right panel (the plugin tabs) as narrow as
          they like.  Qt keeps a panel at least as wide as the widest of its
          tabs, including the hidden ones (e.g., the row of buttons of
          ginga's Contents tab); this makes Qt ignore their width, and what
          does not fit in a narrow panel is clipped.
        - When the window is resized, only the width of the images changes;
          the side panels keep theirs.
        """
        try:
            widget = self.shell.ds.get_ws('right').get_widget()
        except (KeyError, AttributeError):
            return
        # The pane of the splitter that holds the right workspace
        while (
            widget.parentWidget() is not None
            and not isinstance(widget.parentWidget(), QtWidgets.QSplitter)
        ):
            widget = widget.parentWidget()
        splitter = widget.parentWidget()
        if splitter is None:
            return
        policy = widget.sizePolicy()
        policy.setHorizontalPolicy(QtWidgets.QSizePolicy.Policy.Ignored)
        widget.setSizePolicy(policy)
        # The images are in the middle pane
        for i in range(splitter.count()):
            splitter.setStretchFactor(i, 1 if i == 1 else 0)

    #: Key sequence that presses the **Continue** button
    continue_key = 'Ctrl+Return'

    #: Key sequence that presses the **Align channels** button
    align_key = 'Ctrl+Shift+A'

    def _add_align_button(self):
        """
        Add the **Align channels** button to the toolbar of the channels,
        after the buttons that add and delete a channel, and its key binding;
        see :meth:`align_cb`.
        """
        self._align_btn = None
        try:
            toolbar = self.shell.ds.get_ws('channels').toolbar
        except (AttributeError, KeyError):
            toolbar = None
        if toolbar is None:
            log.warning('Could not add the Align channels button to the PypeIt viewer.')
        else:
            toolbar.add_separator()
            btn = Widgets.Button('ALIGN')
            btn.set_tooltip(
                'Give all channels with an image of the same shape the pan, zoom, '
                'and orientation of the channel in view (once; the channels are not '
                f'linked).  Key: {self.align_key} (Cmd+Shift+A on macOS).'
            )
            btn.add_callback('activated', lambda w: self.align_cb())
            toolbar.add_widget(btn)
            self._align_btn = btn
        try:
            shortcut = QShortcut(QKeySequence(self.align_key), self.shell.w.root.get_widget())
            shortcut.setContext(QtCore.Qt.ShortcutContext.ApplicationShortcut)
            shortcut.activated.connect(self.align_cb)
            self._align_shortcut = shortcut
        except Exception as e:
            log.warning(f'Could not bind {self.align_key} to Align channels: {e}')

    def align_cb(self):
        """
        Align all channels with the channel in view; see
        :meth:`align_channels`.
        """
        channel = self.shell.get_current_channel()
        if channel is None:
            self.shell.status_msg('No channel to align with.')
            return
        aligned = self.align_channels(chname=channel.name)
        self.shell.status_msg(
            f'Aligned {len(aligned)} channel{"" if len(aligned) == 1 else "s"} with '
            f'{channel.name}.' if len(aligned) > 0
            else f'No other channel has an image of the same shape as {channel.name}.'
        )

    def _add_continue_button(self):
        """
        Add the **Continue** button to the status bar and its key binding.

        The button is enabled while a display waits for the user; see
        :meth:`show` and :meth:`set_waiting`.
        """
        self._continue_btn = None
        try:
            holder = self.shell.ds.node['status'].widget
        except (AttributeError, KeyError):
            log.warning('Could not add the Continue button to the PypeIt viewer.')
            return
        btn = Widgets.Button('Continue')
        btn.set_tooltip(f'Let PypeIt continue ({self.continue_key}; Cmd+Return on macOS)')
        btn.add_callback('activated', lambda w: self.continue_())
        btn.set_enabled(False)
        holder.add_widget(btn, stretch=0)
        self._continue_btn = btn
        try:
            shortcut = QShortcut(QKeySequence(self.continue_key), self.shell.w.root.get_widget())
            shortcut.setContext(QtCore.Qt.ShortcutContext.ApplicationShortcut)
            shortcut.activated.connect(self.continue_)
            self._continue_shortcut = shortcut
        except Exception as e:
            log.warning(f'Could not bind {self.continue_key} to Continue: {e}')

    def _update_continue(self):
        """
        Enable the Continue button if anything waits for the user.
        """
        waiting = len(self._waiting) > 0 or self._message is not None
        if self._continue_btn is not None:
            self._continue_btn.set_enabled(waiting)
        if waiting:
            messages = [m for m in [self._message] + self._waiting if m is not None and len(m) > 0]
            message = messages[0] if len(messages) > 0 else 'press Continue to let PypeIt continue'
            self._set_title(message=message)
            self.shell.status_msg(f'PypeIt is paused: {message}.')
        else:
            self._set_title()
            self.shell.status_msg('')

    def set_waiting(self, messages):
        """
        Set the displays sent by other processes that wait for the user to
        press **Continue**.

        Can be called from any thread.

        Parameters
        ----------
        messages : :obj:`list`
            What the user is asked to check, for each waiting display.
        """
        if threading.get_ident() == self.shell.gui_thread_id:
            self._set_waiting(messages)
        else:
            self.shell.gui_do(self._set_waiting, messages)

    def _set_waiting(self, messages):
        """
        Set the waiting displays; see :meth:`set_waiting`.
        """
        self._waiting = list(messages)
        self._update_continue()
        if len(self._waiting) > 0:
            self._raise_window()

    def continue_(self):
        """
        Let anything waiting for the user continue: :meth:`show`, and the
        displays sent by other processes that wait for the user.
        """
        self._continue = True
        try:
            plugin = self.shell.gpmon.get_plugin('PypeItRemote')
        except KeyError:
            return
        if self.shell.gpmon.is_active('PypeItRemote'):
            plugin.jobs.continue_waiting()

    def _window_close_cb(self, w):
        """
        Window-close callback: end the process, or hide the window.
        """
        if self.standalone:
            self._quit = True
            return
        w.hide()
        self._continue = True

    #: Title of the viewer window
    title = 'PypeIt'

    def _set_title(self, message=None):
        """
        Set the window title, including a message if provided.
        """
        title = self.title if message is None else f'{self.title}: {message}'
        for win in self.shell.ds.toplevels:
            win.set_title(title)

    def _raise_window(self):
        """
        Show the window and bring it to the front.
        """
        for win in self.shell.ds.toplevels:
            win.show()
            win.raise_()

    def show(self, block=True, message=None):
        """
        Raise the viewer window and, by default, wait for the user to press
        **Continue**.

        Parameters
        ----------
        block : :obj:`bool`, optional
            If True, run the ginga event loop until the user presses
            **Continue** (or closes the window, which only hides it).  If
            False, only process pending GUI events and return.  Ignored
            (treated as False) if nobody can press the button; see
            :func:`~pypeit.display.display.wait_for_user`.
        message : :obj:`str`, optional
            Message shown in the window title (and logged) while waiting.  If
            None, the message is "press Continue to let PypeIt continue".
        """
        if self.closed:
            raise PypeItError('The PypeIt viewer has been shut down.')
        self._raise_window()
        self.pending = False
        # Fit the images of new channels to the window
        self.fit_channels()
        if block and not self._can_wait():
            log.info(
                'PypeIt viewer: not waiting for the user (automated or headless session; '
                'see pypeit.display.display.wait_for_user).'
            )
            block = False
        if not block:
            self._update()
            return

        self._continue = False
        self._message = 'press Continue to let PypeIt continue' if message is None else message
        self._update_continue()
        log.info(f'PypeIt viewer: {self._message}.')
        try:
            while not self._continue and not self.shell.ev_quit.is_set():
                self.shell.update_pending(timeout=0.005)
        finally:
            self._message = None
            self.pending = False
            if not self.shell.ev_quit.is_set():
                self._update_continue()
                self._update()

    @staticmethod
    def _can_wait():
        """
        Check if somebody can press **Continue**; see
        :func:`~pypeit.display.display.wait_for_user`.
        """
        return display.wait_for_user(platform=QGuiApplication.instance().platformName())

    def run_forever(self):
        """
        Run the ginga event loop until the window is closed.

        Used by :func:`run_server` and :func:`run_window`.
        """
        self._raise_window()
        while not self._quit and not self.shell.ev_quit.is_set():
            self.shell.update_pending(timeout=0.005)

    def _atexit(self):
        """
        At exit, show anything displayed but never shown, then shut down.

        This makes sure that a display is not silently lost if the calling
        code does not call :meth:`show`.
        """
        # NOTE: sys.last_value is set if the program is ending because of an
        # uncaught exception; never wait for the user in that case.
        if (
            not self.closed and not self.standalone and self.pending
            and not hasattr(sys, 'last_value') and self._can_wait()
        ):
            try:
                self.show(message='press Continue to exit')
            except Exception:
                pass
        self.shutdown()

    def shutdown(self):
        """
        Stop the viewer and release its resources.
        """
        if self.closed:
            return
        self.closed = True
        try:
            if self.shell.gpmon.is_active('PypeItRemote'):
                self.shell.gpmon.get_plugin('PypeItRemote').stop_serving()
        except Exception:
            pass
        try:
            self.shell.stop()
        except Exception:
            pass
        listener = getattr(self.rv, '_gui_log_listener', None)
        if listener is not None:
            listener.stop()
            self.rv._gui_log_listener = None
