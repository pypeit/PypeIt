"""
What each display of the PypeIt viewer shows, and the functions that show it.

Channels
--------

Unless the script was run with ``--no_clear``, a command first deletes all
channels.  With ``--no_clear``, the existing channels are kept; if the
channels of the new display have the same names as existing ones, a suffix
(e.g., ``' (2)'``) is added to the new names, unless the existing channels
show the same file, in which case they are reused.  The channels of each
display are locked together in pan and zoom, independently of the other
displays.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pypeit.display import display
from pypeit.display.viewer import draw
from pypeit.display.viewer.shell import wrap_shell


class Overlay:
    """
    Overlay drawn on the channels of a display, which a view plugin can show
    or hide.

    Parameters
    ----------
    name : :obj:`str`
        Name shown in the view plugin, e.g. ``'Slit edges'``.
    tag : :obj:`str`
        Prefix of the tags of the overlay objects on each channel's canvas;
        must start with ``'pypeit'``.
    func : callable
        Function of :mod:`pypeit.display.display` that draws the overlay,
        called as ``func(viewer, ch, tagpfx=tag, **kwargs)``; e.g.,
        :func:`~pypeit.display.display.show_slits`.
    **kwargs
        Other arguments for ``func``.
    """
    def __init__(self, name, tag, func, **kwargs):
        self.name = name
        self.tag = tag
        self.func = func
        self.kwargs = kwargs
        self.chnames = []
        """Names of the channels the overlay is drawn on (when visible)."""
        self.visible = True

    def draw(self, viewer, ch):
        """
        Draw the overlay on a channel.

        Parameters
        ----------
        viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
            The viewer.
        ch : ``ginga.rv.Channel.Channel``
            The channel.
        """
        self.func(viewer, ch, tagpfx=self.tag, **self.kwargs)

    def remove(self, ch):
        """
        Remove the overlay from a channel.

        Parameters
        ----------
        ch : ``ginga.rv.Channel.Channel``
            The channel.
        """
        draw.clear_overlays(None, ch, tagpfx=self.tag)


class ViewState:
    """
    What a command displayed, handed to the view plugin that controls it.

    Parameters
    ----------
    command : :obj:`str`
        Name of the command; used to re-run it.
    args : :class:`argparse.Namespace`
        Arguments of the command; used to re-run it.
    path : :obj:`str`
        File that was displayed.
    """
    def __init__(self, command, args, path):
        self.command = command
        self.args = args
        self.path = None if path is None else str(path)
        self.chnames = []
        """Names of the channels shown, the first one being the reference."""
        self.overlays = []
        """List of :class:`Overlay` objects."""
        self.slits = None
        """The slits in the display; see :class:`SlitTable`."""
        self.options = {}
        """Additional information for the view plugin, e.g. the detectors."""
        self.data = None
        """Data kept by the view plugin, e.g. to add channels."""
        self.suffix = ''
        """Suffix of the channel names; see :func:`channel_suffix`."""
        self.waveimg = None
        """Wavelength image shown in the cursor readout of the channels."""
        self.rms_img = None
        """Wavelength-RMS image shown in the cursor readout of the channels."""

    def overlays_for(self, names):
        """
        Return the overlays with the given names.

        Parameters
        ----------
        names : :obj:`list`
            Overlay names.

        Returns
        -------
        :obj:`list`
            The :class:`Overlay` objects, in the order of :attr:`overlays`.
        """
        return [overlay for overlay in self.overlays if overlay.name in names]


def _registered_views(fv):
    """
    Return the list of displays known to the ``PypeItRemote`` plugin.

    Displays whose channels have all been deleted are forgotten.
    """
    try:
        views = fv.gpmon.get_plugin('PypeItRemote').views
    except (AttributeError, KeyError):
        return []
    views[:] = [
        state for state in views if any(fv.has_channel(chname) for chname in state.chnames)
    ]
    return views


def channel_suffix(fv, args, command, path, names):
    """
    Select the suffix for the channel names of a new display.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments of the command.  If ``args.clear`` is False (e.g.,
        ``--no_clear``), the existing channels are kept.  If
        ``args.replace_channels`` is defined (e.g., when a view plugin
        re-runs its command), the display replaces those channels, and the
        suffix is ``args.channel_suffix`` (if defined).
    command : :obj:`str`
        Name of the command.
    path : :obj:`str`
        File displayed.
    names : :obj:`list`
        Names of the channels of the new display, without a suffix.

    Returns
    -------
    :obj:`str`
        The suffix: an empty string, unless the names are in use by channels
        that will be kept and that do not show the same file.
    """
    if getattr(args, 'replace_channels', None) is not None:
        return getattr(args, 'channel_suffix', '')
    if getattr(args, 'clear', True):
        return ''
    existing = set(fv.get_channel_names())
    used = [name for name in names if name in existing]
    if len(used) == 0:
        return ''
    _path = None if path is None else str(path)
    for state in _registered_views(fv):
        if state.command == command and state.path == _path and set(used) <= set(state.chnames):
            # The same file is shown again; replace its channels
            return ''
    i = 2
    while any(f'{name} ({i})' in existing for name in names):
        i += 1
    return f' ({i})'


def prepare_display(fv, args, chnames):
    """
    Delete the channels replaced by a new display.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments of the command; see :func:`channel_suffix`.
    chnames : :obj:`list`
        Names of the channels of the new display, which are reused if they
        exist.
    """
    viewer = wrap_shell(fv)
    replace = getattr(args, 'replace_channels', None)
    if replace is not None:
        delete = [name for name in replace if name not in chnames]
    elif getattr(args, 'clear', True):
        delete = [name for name in viewer.channel_names() if name not in chnames]
    else:
        delete = []
    for name in delete:
        viewer.delete_channel(name)


def show_channel(viewer, state, chname, image, cuts=None, overlays=None):
    """
    Show an image and its overlays in a channel.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer.
    state : :class:`ViewState`
        The display the channel belongs to; provides the wavelength and RMS
        images for the cursor readout.
    chname : :obj:`str`
        Name of the channel.
    image : :class:`numpy.ndarray`
        Image to show.
    cuts : :obj:`tuple`, optional
        Lower and upper cut levels.
    overlays : :obj:`list`, optional
        Names of the overlays of ``state`` to draw on the channel.  They are
        only drawn if visible, but the channel is added to their list of
        channels in either case.
    """
    ch = viewer.channel(chname)
    # Only redraw the channel once everything has been added
    with ch.fitsimage.suppress_redraw:
        display.show_image(
            image, chname=chname, waveimg=state.waveimg, rms_img=state.rms_img, cuts=cuts,
            viewer=viewer
        )
        for overlay in state.overlays_for([] if overlays is None else overlays):
            if chname not in overlay.chnames:
                overlay.chnames.append(chname)
            if overlay.visible:
                overlay.draw(viewer, ch)
    if chname not in state.chnames:
        state.chnames.append(chname)


def finish_display(fv, state, plugin_name=None, link=True):
    """
    Link the channels of a display, fit them to the window, and start the
    view plugin that controls it.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    state : :class:`ViewState`
        What was displayed.
    plugin_name : :obj:`str`, optional
        Name of the view plugin, e.g. ``'Spec2dView'``, started on the first
        channel.  If None, no plugin is started.
    link : :obj:`bool`, optional
        Lock the pan, zoom, and orientation of the channels together.
    """
    viewer = wrap_shell(fv)
    chnames = [name for name in state.chnames if fv.has_channel(name)]
    if len(chnames) == 0:
        return
    if link and len(chnames) > 1:
        viewer.set_wcs_match(chnames[0], chnames=chnames)
    viewer.fit_channels(chnames=chnames)
    views = _registered_views(fv)
    # Forget the displays replaced by this one
    views[:] = [view for view in views if not set(view.chnames) & set(chnames)]
    views.append(state)
    if plugin_name is not None:
        channel = fv.get_channel(chnames[0])
        if channel.opmon.is_active(plugin_name):
            fv.stop_local_plugin(chnames[0], plugin_name)
        fv.call_local_plugin_method(chnames[0], plugin_name, 'set_state', [state], {})
        fv.start_local_plugin(chnames[0], plugin_name)
    fv.change_channel(chnames[0])


def display_view(fv, job, state, channels, plugin_name=None, link=True):
    """
    Show the channels of a display and start its view plugin.

    Must be called on a ginga worker thread.  Each channel is shown with a
    separate call to the GUI thread, so that the viewer stays responsive and
    a newer command can cancel the display between channels.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    state : :class:`ViewState`
        What is displayed.  Its list of channels is filled in.
    channels : :obj:`list`
        One dictionary per channel, with the channel name (``chname``,
        without suffix), the ``image``, the cut levels (``cuts``, a tuple or
        None), and the names of the overlays to draw on it (``overlays``, a
        list).
    plugin_name : :obj:`str`, optional
        View plugin started on the first channel; see :func:`finish_display`.
    link : :obj:`bool`, optional
        Lock the pan, zoom, and orientation of the channels together.
    """
    names = [channel['chname'] for channel in channels]
    if state.suffix == '':
        state.suffix = fv.gui_call(
            channel_suffix, fv, state.args, state.command, state.path, names
        )
    chnames = [f'{name}{state.suffix}' for name in names]
    fv.gui_call(prepare_display, fv, state.args, chnames)
    viewer = wrap_shell(fv)
    state.chnames = []
    for channel, chname in zip(channels, chnames):
        job.check_cancel()
        fv.gui_call(
            show_channel, viewer, state, chname, channel['image'], cuts=channel.get('cuts'),
            overlays=channel.get('overlays')
        )
    fv.gui_call(finish_display, fv, state, plugin_name=plugin_name, link=link)
