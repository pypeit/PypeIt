"""
Wrapper for the ginga reference-viewer shell used to display PypeIt data.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import contextlib

from pypeit.display import display
from pypeit.display.viewer import draw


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
    viewer = display.current_viewer()
    return viewer if not viewer.recording and viewer.shell is fv else GingaShellViewer(fv)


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
        # Channels already fit to the window; see fit_channels
        self._fit_channels = set()

    #: This viewer draws what it is asked to show, instead of recording it; see
    #: :class:`~pypeit.display.display.RecordingViewer`
    recording = False

    #: Set when the viewer is shut down
    closed = False

    def draw(self, func, ch=None, **kwargs):
        """
        Draw something in the viewer.

        Parameters
        ----------
        func : :obj:`str`
            Name of the function in :mod:`pypeit.display.viewer.draw`.
        ch : ``ginga.rv.Channel.Channel``, optional
            The channel passed to the function, if any.
        **kwargs
            The other arguments of the function.

        Returns
        -------
        object
            The object returned by the function.
        """
        args = [self] if ch is None else [self, ch]
        return getattr(draw, func)(*args, **kwargs)

    def _update(self, duration=0.):
        """
        Process pending GUI events; nothing to do in the base class.
        """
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
        names = [
            name for name in (self.channel_names() if chnames is None else chnames)
            if name not in self._fit_channels
        ]
        if len(names) == 0:
            return
        if not fit:
            self._fit_channels.update(names)
            return
        self._update(duration=0.05)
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
        """
        Delete all channels.
        """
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
        """
        Wait for a global plugin to start; nothing to do in the base class.
        """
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
        _chnames = (
            self.channel_names() if chnames is None
            else [name for name in chnames if self.shell.has_channel(name)]
        )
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
                keys = [
                    key for key in self.linked_settings
                    if other.group.get(key) is not ref.group[key]
                ]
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
            others = {
                name: self.channel(name).fitsimage for name in self.channel_names()
                if name != chname
            }
            others = {
                name: fi for name, fi in others.items()
                if getattr(fi.get_image(), 'shape', None) == shape
            }
            for fi in others.values():
                stack.enter_context(fi.suppress_redraw)
            for name, fi in others.items():
                ref.get_settings().copy_settings(
                    fi.get_settings(), keylist=list(self.linked_settings)
                )
                aligned.append(name)
        return aligned
