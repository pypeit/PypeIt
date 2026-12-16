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
``PypeItRemote`` plugin (:mod:`pypeit.display.pypeit_remote`).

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
import os
import socket
import sys
import threading
import time
from pathlib import Path

from pypeit import log
from pypeit import PypeItError
from pypeit.display import remote

_viewer = None


def get_ginga_home():
    """
    Return the directory with the ginga preferences used by PypeIt's viewer.

    PypeIt's viewer keeps its own ginga preferences, separate from those of a
    standalone ginga (in ``~/.ginga``).

    Returns
    -------
    `Path`_
        Directory with the ginga preferences, ``~/.pypeit/ginga``.
    """
    return Path.home() / '.pypeit' / 'ginga'


def wait_for_user():
    """
    Check if displays should wait for the user to press **Continue**.

    Displays do not wait when nobody can press it:

        - when running under ``pytest``, or

        - when Qt runs without a display (the ``offscreen`` or ``minimal``
          Qt platforms; e.g., with ``QT_QPA_PLATFORM=offscreen``).

    Returns
    -------
    :obj:`bool`
        True if displays should wait for the user.
    """
    if 'PYTEST_CURRENT_TEST' in os.environ:
        return False
    platform = os.environ.get('QT_QPA_PLATFORM', '')
    try:
        from qtpy.QtGui import QGuiApplication
        app = QGuiApplication.instance()
        if app is not None:
            platform = app.platformName()
    except Exception:
        pass
    return platform.split(':')[0] not in ['offscreen', 'minimal']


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
    try:
        from qtpy import QtWidgets
    except ImportError:
        yield
        return
    existing = QtWidgets.QApplication.instance()
    if existing is None:
        yield
        return
    real = QtWidgets.QApplication

    class _ExistingApplication(real):
        def __new__(cls, *args, **kwargs):
            return existing

    QtWidgets.QApplication = _ExistingApplication
    try:
        yield
    finally:
        QtWidgets.QApplication = real


def get_viewer():
    """
    Return the PypeIt viewer of this process, creating it if necessary.

    Returns
    -------
    :class:`PypeItViewer`
        The viewer.
    """
    global _viewer
    if _viewer is None or _viewer.closed:
        _viewer = PypeItViewer()
    return _viewer


def viewer_exists():
    """
    Check if a PypeIt viewer has already been created in this process.

    Returns
    -------
    :obj:`bool`
        True if the viewer exists and has not been shut down.
    """
    return _viewer is not None and not _viewer.closed


def show(block=True, message=None):
    """
    Show the PypeIt viewer of this process and, by default, wait for the user.

    This is a convenience wrapper for :meth:`PypeItViewer.show` that does
    nothing if no viewer has been created in this process.

    Parameters
    ----------
    block : :obj:`bool`, optional
        If True, run the ginga event loop until the user presses
        **Continue**.  If False, only process pending GUI events and return.
    message : :obj:`str`, optional
        Message shown in the window title while waiting.
    """
    if not viewer_exists():
        return
    _viewer.show(block=block, message=message)


def wrap_shell(fv):
    """
    Return the viewer wrapper for a ginga shell.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.

    Returns
    -------
    :class:`GingaShellViewer`
        The PypeIt viewer of this process if ``fv`` is its shell, otherwise a
        new wrapper for ``fv``.
    """
    if viewer_exists() and _viewer.shell is fv:
        return _viewer
    return GingaShellViewer(fv)


def _open_server(port=None):
    """
    Open the socket on which the PypeIt viewer listens.

    Parameters
    ----------
    port : :obj:`int`, optional
        Local port to listen on.  If None, use the first free port in
        :func:`~pypeit.display.remote.get_ports`.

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
        running, reply = remote.find_viewer()
        if running is not None:
            raise PypeItError(f'A PypeIt viewer (process {reply.get("pid")}) is already running '
                              f'on port {running}.  Use --port to open another one.')
    ports = remote.get_ports() if port is None else [port]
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
            reply = remote.ping(_port)
        except PypeItError:
            continue
        if reply is not None and remote.is_own_viewer(reply):
            raise PypeItError(f'A PypeIt viewer (process {reply.get("pid")}) is already running '
                              f'on port {_port}.  Use --port to open another one.')
    if port is None:
        raise PypeItError(f'Ports {ports[0]} to {ports[-1]} are all used by other programs; use '
                          '--port to choose another port.')
    raise PypeItError(f'Port {port} is used by another program (or user); use --port to choose '
                      'another port.')


def run_server(port=None):
    """
    Run the PypeIt viewer and serve the requests of the PypeIt scripts until
    its window is closed.

    This is what ``pypeit_ginga`` runs.

    Parameters
    ----------
    port : :obj:`int`, optional
        Local port to listen on.  If None, use the first free port in
        :func:`~pypeit.display.remote.get_ports`; this is only allowed if this
        user does not already run a PypeIt viewer.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the viewer cannot listen on the port; see
        :func:`_open_server`.
    """
    # Bind the port *before* building the viewer, so that a second viewer
    # never opens a window.
    server = _open_server(port=port)

    global _viewer
    _viewer = PypeItViewer(standalone=True)
    try:
        plugin = _viewer.get_global_plugin('PypeItRemote')
        plugin.jobs.waiting_callback = _viewer.set_waiting
        plugin.serve(server)
        log.info(f'PypeIt viewer listening on port {server.getsockname()[1]}.')
        _viewer.run_forever()
    finally:
        _viewer.shutdown()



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
        shows (e.g., :func:`~pypeit.display.display.launch_qlview`).
    title : :obj:`str`, optional
        Title of the window.  If None, the default title is used.
    """
    global _viewer
    _viewer = PypeItViewer(standalone=True)
    try:
        if title is not None:
            _viewer.title = title
            _viewer._set_title()
        start(_viewer)
        _viewer.run_forever()
    finally:
        _viewer.shutdown()

class GingaShellViewer:
    """
    Thin wrapper around a ginga reference-viewer shell used by the PypeIt
    display functions (see :mod:`pypeit.display.display`).

    The wrapper can be used with any ginga shell, including that of a
    standalone ginga that has loaded the PypeIt plugins.  PypeIt's own
    viewer is :class:`PypeItViewer`.

    Parameters
    ----------
    shell : ``ginga.rv.Control.GingaShell``
        The ginga reference-viewer shell.
    """
    def __init__(self, shell):
        self.shell = shell
        #: Set when something has been displayed but not yet shown; see
        #: :meth:`PypeItViewer.show`.
        self.pending = False
        self.dc = None
        # Channels already fit to the window; see fit_channels
        self._fit_channels = set()

    def _update(self, duration=0.):
        """Process pending GUI events; nothing to do in the base class."""
        pass

    def fit_channels(self, chnames=None, fit=True):
        """
        Fit the images of channels to the window.

        Images loaded before the window has its final size are not fit to the
        window, so this should be done once the window is shown.  Each
        channel is fit only once, so that the pan and zoom chosen by the user
        are kept.  Channels with linked pan and zoom (see
        :meth:`set_wcs_match`) are fit together.

        Parameters
        ----------
        chnames : :obj:`list`, optional
            Names of the channels to fit.  If None, fit all channels that have
            not been fit before.
        fit : :obj:`bool`, optional
            If False, only record that the channels do not need to be fit
            (e.g., because they were linked to channels already shown).
        """
        names = [name for name in (self.channel_names() if chnames is None else chnames)
                    if name not in self._fit_channels]
        if len(names) == 0:
            return
        if not fit:
            self._fit_channels.update(names)
            return
        self._update(0.05)
        fitted = []
        for name in names:
            if not self.shell.has_channel(name):
                continue
            fi = self.channel(name).fitsimage
            self._fit_channels.add(name)
            # Fitting one of a set of linked channels fits all of them
            scale = fi.get_settings().group['scale']
            if fi.get_image() is None or any(scale is s for s in fitted):
                continue
            fi.zoom_fit()
            fitted.append(scale)

    # ------------------------------------------------------------------
    # Channels and plugins

    def canvas_types(self):
        """
        Return the ginga canvas types (see ``ginga.canvas.CanvasObject``).

        Returns
        -------
        ``ginga.misc.Bunch.Bunch``
            The canvas types; e.g., ``dc.Path``, ``dc.Text``.
        """
        if self.dc is None:
            from ginga.canvas.CanvasObject import get_canvas_types
            self.dc = get_canvas_types()
        return self.dc

    def channel(self, chname):
        """
        Return a ginga channel, creating it if it does not exist.

        Parameters
        ----------
        chname : :obj:`str`
            Channel name.

        Returns
        -------
        ``ginga.rv.Channel.Channel``
            The channel.
        """
        return self.shell.get_channel_on_demand(chname)

    def channel_names(self):
        """
        Return the names of the existing channels.

        Returns
        -------
        :obj:`list`
            Channel names.
        """
        return list(self.shell.get_channel_names())

    def delete_channel(self, chname):
        """
        Delete a channel, if it exists.

        Parameters
        ----------
        chname : :obj:`str`
            Channel name.
        """
        if self.shell.has_channel(chname):
            self.shell.delete_channel(chname)
        self._fit_channels.discard(chname)

    def clear_all(self):
        """Delete all channels."""
        for chname in self.channel_names():
            self.shell.delete_channel(chname)
        self._fit_channels.clear()
        self._update()

    def get_global_plugin(self, name):
        """
        Start (if necessary) and return a global ginga plugin.

        Parameters
        ----------
        name : :obj:`str`
            Plugin name.

        Returns
        -------
        ``ginga.GingaPlugin.GlobalPlugin``
            The plugin object, with its GUI built.
        """
        gpmon = self.shell.gpmon
        if not gpmon.is_active(name):
            self.shell.start_global_plugin(name)
            self._wait_for_plugin(name)
        return gpmon.get_plugin(name)

    def _wait_for_plugin(self, name):
        """Wait for a global plugin to start; nothing to do in the base class."""
        pass

    #: Viewer settings shared by channels linked with :meth:`set_wcs_match`
    linked_settings = ('scale', 'pan', 'flip_x', 'flip_y', 'swap_xy', 'rot_deg')

    def set_wcs_match(self, chname, chnames=None):
        """
        Match the pan, zoom, and orientation of channels to a reference.

        PypeIt images do not have a sky WCS, so the channels are matched in
        pixel coordinates: the channel viewers share the same pan, scale,
        flip, swap, and rotation settings.  Panning or zooming in any one of
        the channels changes all of them.

        Parameters
        ----------
        chname : :obj:`str`
            Name of the reference channel.
        chnames : :obj:`list`, optional
            Names of the channels to match to the reference.  If None, all
            channels are matched.
        """
        _chnames = self.channel_names() if chnames is None \
                        else [name for name in chnames if self.shell.has_channel(name)]
        ref = self.channel(chname).fitsimage.get_settings()
        # Hold the redraws of all channels until all settings are shared, so
        # that each channel is only redrawn once.
        with contextlib.ExitStack() as stack:
            for name in _chnames:
                stack.enter_context(self.channel(name).fitsimage.suppress_redraw)
            for name in _chnames:
                if name == chname:
                    continue
                other = self.channel(name).fitsimage.get_settings()
                keys = [key for key in self.linked_settings
                            if other.group.get(key) is not ref.group[key]]
                if len(keys) > 0:
                    ref.share_settings(other, keylist=keys)
        self._update()

    def align_channels(self, chname=None):
        """
        Copy the pan, zoom, and orientation of a channel to all other
        channels with an image of the same shape.

        The settings are copied once; unlike :meth:`set_wcs_match`, the
        channels are not linked.  Channels with an image of another shape
        (e.g., another detector or binning), or without an image, are not
        changed, because the same pixel coordinates would point elsewhere.

        Parameters
        ----------
        chname : :obj:`str`, optional
            Name of the reference channel.  If None, use the channel in view.

        Returns
        -------
        :obj:`list`
            The names of the channels aligned with the reference.
        """
        if chname is None:
            channel = self.shell.get_current_channel()
            if channel is None:
                return []
            chname = channel.name
        ref = self.channel(chname).fitsimage
        image = ref.get_image()
        shape = getattr(image, 'shape', None)
        if shape is None:
            return []
        aligned = []
        # Hold the redraws until all settings are copied, so that each
        # channel is only redrawn once, even if it is linked to others
        with contextlib.ExitStack() as stack:
            others = {name: self.channel(name).fitsimage for name in self.channel_names()
                        if name != chname}
            others = {name: fi for name, fi in others.items()
                        if getattr(fi.get_image(), 'shape', None) == shape}
            for fi in others.values():
                stack.enter_context(fi.suppress_redraw)
            for name, fi in others.items():
                ref.get_settings().copy_settings(fi.get_settings(),
                                                 keylist=list(self.linked_settings))
                aligned.append(name)
        return aligned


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
        # NOTE: ginga must choose its widget toolkit before any of its widget
        # or canvas-type modules are imported, so all ginga imports that touch
        # the GUI happen here, not at the top of the module.
        from ginga.rv.main import ReferenceViewer, default_layout, plugins

        from pypeit.display import pypeit_plugin_specs

        class _ReferenceViewer(ReferenceViewer):
            def setup(self):
                # The PypeIt viewer does not need ginga's HTTP server
                self.settings.set(http_server=False)
                return super().setup()

            def process_args(self, args):
                # Never show ginga's splash (banner) dialog, which the user
                # must close before using the viewer.
                # NOTE: ginga (at least up to 7.6.0) sets showBanner to the
                # value of its --nosplash option, i.e., --nosplash *shows*
                # the banner.  Set it here, after the options are applied.
                self.settings.set(showBanner=False)
                return super().process_args(args)

            def run(self):
                # Do not enter ginga's own (blocking) event loop or call
                # sys.exit when it ends; PypeIt drives the loop.
                pass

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
        self.rv = _ReferenceViewer(layout=default_layout, plugins=plugins, appname='ginga',
                                   basedir=str(basedir), channels=[])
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

        self._update(0.2)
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
        """Process pending GUI events for (at least) the given duration."""
        tstart = time.perf_counter()
        while True:
            self.shell.update_pending(timeout=0.001)
            if time.perf_counter() - tstart >= duration:
                break

    def _wait_for_plugin(self, name):
        """Process GUI events until a global plugin has started."""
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
        from qtpy import QtWidgets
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
        from qtpy import QtWidgets
        try:
            widget = self.shell.ds.get_ws('right').get_widget()
        except (KeyError, AttributeError):
            return
        # The pane of the splitter that holds the right workspace
        while widget.parentWidget() is not None \
                and not isinstance(widget.parentWidget(), QtWidgets.QSplitter):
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
            from ginga.gw import Widgets
            toolbar.add_separator()
            btn = Widgets.Button('ALIGN')
            btn.set_tooltip('Give all channels with an image of the same shape the pan, zoom, '
                            'and orientation of the channel in view (once; the channels are not '
                            f'linked).  Key: {self.align_key} (Cmd+Shift+A on macOS).')
            btn.add_callback('activated', lambda w: self.align_cb())
            toolbar.add_widget(btn)
            self._align_btn = btn
        try:
            from qtpy.QtGui import QKeySequence
            from ginga.qtw.QtHelp import QtCore, QShortcut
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
        aligned = self.align_channels(channel.name)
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
        from ginga.gw import Widgets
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
            from qtpy.QtGui import QKeySequence
            from ginga.qtw.QtHelp import QtCore, QShortcut
            shortcut = QShortcut(QKeySequence(self.continue_key),
                                 self.shell.w.root.get_widget())
            shortcut.setContext(QtCore.Qt.ShortcutContext.ApplicationShortcut)
            shortcut.activated.connect(self.continue_)
            self._continue_shortcut = shortcut
        except Exception as e:
            log.warning(f'Could not bind {self.continue_key} to Continue: {e}')

    def _update_continue(self):
        """Enable the Continue button if anything waits for the user."""
        waiting = len(self._waiting) > 0 or self._message is not None
        if self._continue_btn is not None:
            self._continue_btn.set_enabled(waiting)
        if waiting:
            messages = [m for m in [self._message] + self._waiting
                            if m is not None and len(m) > 0]
            message = messages[0] if len(messages) > 0 \
                        else 'press Continue to let PypeIt continue'
            self._set_title(message)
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
        """Set the waiting displays; see :meth:`set_waiting`."""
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
        """Window-close callback: end the process, or hide the window."""
        if self.standalone:
            self._quit = True
            return
        w.hide()
        self._continue = True

    #: Title of the viewer window
    title = 'PypeIt'

    def _set_title(self, message=None):
        """Set the window title, including a message if provided."""
        title = self.title if message is None else f'{self.title}: {message}'
        for win in self.shell.ds.toplevels:
            win.set_title(title)

    def _raise_window(self):
        """Show the window and bring it to the front."""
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
            :func:`wait_for_user`.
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
        if block and not wait_for_user():
            log.info('PypeIt viewer: not waiting for the user (automated or headless session; '
                     'see pypeit.display.viewer.wait_for_user).')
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
        if not self.closed and not self.standalone and self.pending \
                and not hasattr(sys, 'last_value') and wait_for_user():
            try:
                self.show(message='press Continue to exit')
            except Exception:
                pass
        self.shutdown()

    def shutdown(self):
        """Stop the viewer and release its resources."""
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
