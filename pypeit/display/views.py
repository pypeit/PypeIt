"""
View plugins that control the displays made by the PypeIt ginga scripts.

Plugin Type: Local
==================

``Spec2dView``, ``EdgesView``, ``FlatsView``, ``CalibView``, ``TiltsView`` and
``FileView`` are local plugins.  The ``PypeItRemote`` plugin opens one on the
first channel of a display made by ``pypeit_show_2dspec``,
``pypeit_chk_edges``, ``pypeit_chk_flats``, ``pypeit_show_calib`` or
``pypeit_chk_tilts``, respectively; ``FileView`` is used by
``pypeit_view_fits``, ``pypeit_show_pixflat``, ``pypeit_chk_scattlight`` and
``pypeit_chk_alignments``.
They are not meant to be opened by hand.  Each display has its own panel, so
files shown with ``--no_clear`` can be controlled independently.

Control panel
-------------

The plugin panel has up to five parts:

- **File**: the path of the file being displayed.  **Reload** reads it
  again, e.g. after re-running a reduction step.  To show another file in
  its place (with the same options), enter its path and press Return or
  **Reload**; a relative path is relative to the directory of the file
  shown.

- **Overlays**: check boxes that show or hide each overlay, e.g. the slit
  edges and IDs, the object traces and names, or the tilt fits, in all
  channels of the display at once.

- **Channels**: for ``pypeit_show_2dspec``, check boxes that add or remove
  each channel.  The other channels are not changed.

- **Options**: options of the script that made the display, e.g. the
  detector shown by ``pypeit_show_2dspec`` or the flats shown by
  ``pypeit_chk_flats``.  **Show** re-displays the file with the new options.

- **Slits**: the slits (or echelle orders) in the display.  Clicking a
  slit (or selecting it with the arrow keys) pans all channels of the display
  across to it, keeping the spectral position and the zoom.  If you are
  zoomed out so far that the widest slit fills less than about a third of
  the window, the display first zooms in to that level, which is the same
  for all slits.  Click a column header to sort the table.

Errors from **Reload** and **Show** are reported in the ginga Errors tab.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import argparse
import inspect
from pathlib import Path

import numpy as np

from ginga import GingaPlugin
from ginga.gw import Widgets

from pypeit import __version__
from pypeit.display import remote_handlers
from pypeit.display import spec2d_data
from pypeit.display.viewer import wrap_shell

__all__ = ['Spec2dView', 'EdgesView', 'FlatsView', 'CalibView', 'TiltsView', 'FileView']


def slit_zoom(width, window_size, transforms, rot_deg, fill=1/3, max_scale=8.):
    """
    Return the zoom (scale) at which a slit fills a fraction of the window.

    The slit width is along the spatial (data x) axis, which is shown along
    the window x axis unless the axes are swapped or the image is rotated.

    Parameters
    ----------
    width : :obj:`float`
        Slit width, in pixels.
    window_size : :obj:`tuple`
        Width and height of the window, in screen pixels.
    transforms : :obj:`tuple`
        The ``(flip_x, flip_y, swap_xy)`` transforms of the viewer.
    rot_deg : :obj:`float`
        The rotation of the viewer, in degrees.
    fill : :obj:`float`, optional
        Fraction of the window filled by the slit.
    max_scale : :obj:`float`, optional
        Maximum zoom.

    Returns
    -------
    :obj:`float`
        The scale, in screen pixels per image pixel.
    """
    swap_xy = transforms[2]
    # Direction of the spatial axis in the window, before the rotation
    ux, uy = (0., 1.) if swap_xy else (1., 0.)
    rot = np.radians(rot_deg)
    cx = abs(ux*np.cos(rot) - uy*np.sin(rot))
    cy = abs(ux*np.sin(rot) + uy*np.cos(rot))
    span = max(width, 1.) / fill
    scales = [size / (span*c) for size, c in zip(window_size, (cx, cy)) if c > 1e-3]
    return min(min(scales), max_scale)


class PypeItView(GingaPlugin.LocalPlugin):
    """
    Base class for the plugins that control a PypeIt display.

    The plugin receives a :class:`~pypeit.display.remote_handlers.ViewState`
    from the command that made the display, through :meth:`set_state`, before
    it is started.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    fitsimage : ``ginga.ImageView.ImageViewBase``
        The viewer of the channel the plugin is opened on.
    """
    script = 'a PypeIt display script'
    """Name of the script that makes the displays controlled by the plugin."""

    file_arg = 'file'
    """Name of the argument of the command with the file displayed."""

    def __init__(self, fv, fitsimage):
        super().__init__(fv, fitsimage)
        self.state = None
        self.w = None
        # Index in the slit table of the slit with each ID shown in the table
        self.slit_index = {}
        self.gui_up = False

    def set_state(self, state):
        """
        Set what the display shows; called before the plugin is started.

        Parameters
        ----------
        state : :class:`~pypeit.display.remote_handlers.ViewState`
            What was displayed.
        """
        self.state = state

    def build_options(self, vbox):
        """
        Add the widgets of the script options to the Options frame.

        Subclasses with options override this, and :meth:`options_args`.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.

        Returns
        -------
        :obj:`bool`
            True if any widgets were added.
        """
        return False

    def options_args(self, args):
        """
        Return the command arguments updated with the options set in the panel.

        Parameters
        ----------
        args : `argparse.Namespace`_
            A copy of the current arguments, which may be changed.

        Returns
        -------
        `argparse.Namespace`_
            The arguments to re-run the command with.
        """
        return args

    def build_extra(self, vbox):
        """
        Add frames between the Overlays and Options frames.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the frames.
        """
        pass

    def build_gui(self, container):
        """
        Construct the plugin panel.

        Parameters
        ----------
        container : ``ginga.gw.Widgets.VBox``
            Container for the panel.
        """
        top = Widgets.VBox()
        top.set_border_width(4)
        vbox = Widgets.VBox()
        vbox.set_spacing(4)
        self.w = {}

        # NOTE: Labels with long text are wrapped or clipped; otherwise, Qt
        # keeps the panel at least as wide as the text, leaving less room for
        # the images.
        if self.state is None:
            label = Widgets.Label(f'Nothing to control: use {self.script} to display data.')
            label.get_widget().setWordWrap(True)
            vbox.add_widget(label, stretch=0)
        else:
            vbox.add_widget(self._build_file_frame(), stretch=0)
            if len(self.state.overlays) > 0:
                vbox.add_widget(self._build_overlay_frame(), stretch=0)
            self.build_extra(vbox)
            fr = Widgets.Frame('Options')
            opts = Widgets.VBox()
            opts.set_spacing(2)
            if self.build_options(opts):
                btn = Widgets.Button('Show')
                btn.set_tooltip('Display the file again with these options')
                btn.add_callback('activated', lambda w: self.show_cb())
                opts.add_widget(btn, stretch=0)
                fr.set_widget(opts)
                vbox.add_widget(fr, stretch=0)
            if self.state.slits is not None:
                vbox.add_widget(self._build_slit_frame(), stretch=1)
            self.w['status'] = Widgets.Label('')
            self.w['status'].get_widget().setWordWrap(True)
            vbox.add_widget(self.w['status'], stretch=0)

        # The slit table takes up any extra height; without it, a spacer
        # keeps the widgets together at the top, above the buttons
        has_table = self.state is not None and self.state.slits is not None
        top.add_widget(vbox, stretch=1 if has_table else 0)
        if not has_table:
            top.add_widget(Widgets.Label(''), stretch=1)
        btns = Widgets.HBox()
        btns.set_spacing(3)
        btn = Widgets.Button('Close')
        btn.add_callback('activated', lambda w: self.close())
        btns.add_widget(btn, stretch=0)
        btn = Widgets.Button('Help')
        btn.add_callback('activated', lambda w: self.help())
        btns.add_widget(btn, stretch=0)
        btns.add_widget(Widgets.Label(''), stretch=1)
        top.add_widget(btns, stretch=0)
        container.add_widget(top, stretch=1)
        self.gui_up = True

    def _build_file_frame(self):
        """
        Build the File frame, which shows the path of the file, like the
        ``Spec1dView`` plugin.

        Returns
        -------
        ``ginga.gw.Widgets.Frame``
            The frame.
        """
        fr = Widgets.Frame('File')
        hbox = Widgets.HBox()
        hbox.set_spacing(4)
        hbox.add_widget(Widgets.Label('File:'), stretch=0)
        entry = Widgets.TextEntry()
        entry.set_text('' if self.state.path is None else str(self.state.path))
        entry.set_tooltip('Path of the file shown.  Enter the path of another file and press '
                          'Return (or Reload) to show it instead; a relative path is relative '
                          'to the directory of the file shown.')
        entry.add_callback('activated', lambda w: self.reload_cb())
        self.w['file'] = entry
        hbox.add_widget(entry, stretch=1)
        btn = Widgets.Button('Reload')
        btn.set_tooltip('Read the file (the one entered, if changed) and display it')
        btn.add_callback('activated', lambda w: self.reload_cb())
        hbox.add_widget(btn, stretch=0)
        fr.set_widget(hbox)
        return fr

    def _build_overlay_frame(self):
        """
        Build the Overlays frame.

        Returns
        -------
        ``ginga.gw.Widgets.Frame``
            The frame.
        """
        fr = Widgets.Frame('Overlays')
        vbox = Widgets.VBox()
        for overlay in self.state.overlays:
            cb = Widgets.CheckBox(overlay.name)
            cb.set_state(overlay.visible)
            cb.add_callback('activated', self.toggle_overlay_cb, overlay)
            vbox.add_widget(cb, stretch=0)
        self.build_overlay_options(vbox)
        fr.set_widget(vbox)
        return fr

    def build_overlay_options(self, vbox):
        """
        Add widgets that change how the overlays are drawn to the Overlays
        frame.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.
        """
        pass

    def _build_slit_frame(self):
        """
        Build the Slits frame with the slit table.

        Returns
        -------
        ``ginga.gw.Widgets.Frame``
            The frame.
        """
        table = self.state.slits
        fr = Widgets.Frame('Slits' if table.id_name == 'Slit' else 'Orders')
        tree_view = Widgets.TreeView(selection='single', sortable=True)
        # The column types make the columns sort numerically
        columns = [(table.id_name, 'id', 'int'), ('Center', 'center', 'float'),
                   ('Width', 'width', 'float')]
        if table.maskdef_ids is not None:
            columns.insert(1, ('Mask ID', 'maskdef_id', 'int'))
        tree_view.setup_table(columns, 1, 'id')
        # NOTE: The TreeView reports a selected row by the text of its ID
        # column (the leaf key), so the rows must be keyed by that text.  The
        # slit (spat_id) and order IDs are unique.
        tree = {}
        self.slit_index = {}
        for row in table.rows():
            key = str(row['id'])
            self.slit_index[key] = row['index']
            tree[key] = dict(
                id=row['id'], maskdef_id='' if row['maskdef_id'] is None else row['maskdef_id'],
                center=round(row['center'], 1), width=round(row['width'], 1)
            )
        tree_view.set_tree(tree)
        # A new selection (by a click or the arrow keys) goes to the slit
        tree_view.add_callback('selected', self.select_slit_cb)
        # Clicking the selected row does not change the selection, so the
        # clicks are caught as well, to go back to the slit after panning
        # away.  (A click on another row goes to the slit twice, which is
        # harmless.)
        tree_view.get_widget().itemClicked.connect(self.click_slit_cb)
        self.w['slits'] = tree_view
        fr.set_widget(tree_view)
        return fr

    def toggle_overlay_cb(self, w, state, overlay):
        """
        Callback of an overlay check box: show or hide the overlay in all
        channels of the display.

        Parameters
        ----------
        w : ``ginga.gw.Widgets.CheckBox``
            The check box.
        state : :obj:`bool`
            True to show the overlay.
        overlay : :class:`~pypeit.display.remote_handlers.Overlay`
            The overlay.
        """
        overlay.visible = state
        self.redraw_overlay(overlay)

    def redraw_overlay(self, overlay):
        """
        Redraw (or remove, if hidden) an overlay in all channels of the
        display.

        Parameters
        ----------
        overlay : :class:`~pypeit.display.remote_handlers.Overlay`
            The overlay.
        """
        viewer = wrap_shell(self.fv)
        for chname in overlay.chnames:
            if not self.fv.has_channel(chname):
                continue
            ch = self.fv.get_channel(chname)
            with ch.fitsimage.suppress_redraw:
                overlay.remove(ch)
                if overlay.visible:
                    overlay.draw(viewer, ch)

    def select_slit_cb(self, w, selected):
        """
        Callback of the slit table; see :meth:`goto_slit`.

        Parameters
        ----------
        w : ``ginga.gw.Widgets.TreeView``
            The slit table.
        selected : :obj:`dict`
            The selected rows, keyed by the slit ID, as shown in the table.
        """
        if len(selected) > 0:
            self.goto_slit(self.slit_index[list(selected.keys())[0]])

    def click_slit_cb(self, item, column):
        """
        Callback of a click on a row of the slit table; see
        :meth:`goto_slit`.

        Parameters
        ----------
        item : ``QTreeWidgetItem``
            The row clicked.
        column : :obj:`int`
            The column clicked.
        """
        self.goto_slit(self.slit_index[item.text(self.w['slits'].leaf_idx)])

    def reference_viewer(self):
        """
        Return the image viewer of the first channel of the display that
        still exists.

        Returns
        -------
        ``ginga.ImageView.ImageViewBase``
            The viewer, or None if all channels have been deleted.
        """
        for chname in self.state.chnames:
            if self.fv.has_channel(chname):
                return self.fv.get_channel(chname).fitsimage
        return None

    def goto_slit(self, index):
        """
        Pan all channels of the display across to a slit.

        Only the spatial position changes: the slit is centered at the
        current spectral position (if it is within the image), and the zoom
        is kept, so that it is the same for all slits.  The display only
        zooms in if the widest slit fills less than about a third of the
        window across; it then zooms to that level.

        Parameters
        ----------
        index : :obj:`int`
            Index of the slit in the table.
        """
        viewer = self.reference_viewer()
        if viewer is None or viewer.get_image() is None:
            return
        _, spec = viewer.get_pan(coord='data')
        x, y, _ = self.state.slits.position(index, spec=spec)
        min_scale = slit_zoom(self.state.slits.max_width(), viewer.get_window_size(),
                              viewer.get_transforms(), viewer.get_rotation())
        # The channels of the display are linked, so moving the reference
        # moves them all
        with viewer.suppress_redraw:
            if viewer.get_scale() < min_scale:
                viewer.scale_to(min_scale, min_scale)
            viewer.set_pan(x, y, coord='data')

    def rerun(self, args):
        """
        Display the file again, replacing the channels of this display, by
        sending the command to ``PypeItRemote``.

        Parameters
        ----------
        args : `argparse.Namespace`_
            Arguments for the command.
        """
        _args = dict(vars(args))
        _args.update(clear=False, replace_channels=list(self.state.chnames),
                     channel_suffix=self.state.suffix)
        try:
            plugin = self.fv.gpmon.get_plugin('PypeItRemote')
        except KeyError:
            self.fv.show_error('Cannot reload: the PypeItRemote plugin is not available.')
            return
        status = plugin.submit(self.state.command, _args, __version__, notify=True, replace=False)
        if status['state'] == 'error':
            self.fv.show_error(f'{self.state.command} failed: {status["message"]}')
        elif self.gui_up:
            self.w['status'].set_text('Loading... (errors are shown in the Errors tab)')

    def current_args(self):
        """
        Return a copy of the command arguments, with the file entered in the
        File frame.

        Returns
        -------
        `argparse.Namespace`_
            The arguments, or None if the file entered does not exist.
        """
        args = argparse.Namespace(**vars(self.state.args))
        text = self.w['file'].get_text().strip() if 'file' in self.w else ''
        if self.state.path is None or len(text) == 0 or text == str(self.state.path):
            return args
        path = Path(text).expanduser()
        if not path.is_absolute():
            path = Path(self.state.path).parent / path
        if not path.is_file():
            self.fv.show_error(f'File not found: {path}')
            return None
        setattr(args, self.file_arg, str(path.resolve()))
        return args

    def reload_cb(self):
        """
        Read the file (or the one entered in the File frame) and display it
        with the same options.
        """
        args = self.current_args()
        if args is not None:
            self.rerun(args)

    def show_cb(self):
        """
        Display the file (or the one entered in the File frame) with the
        options set in the panel.
        """
        args = self.current_args()
        if args is not None:
            self.rerun(self.options_args(args))

    def help(self, text_kind='rst'):
        """
        Show the help for the plugin as RST text in a ginga tab.

        The help is the docstring of the plugin class, which describes its
        display and options, followed by the description of the panel shared
        by all PypeIt view plugins (the Control panel section of the module
        docstring).

        Parameters
        ----------
        text_kind : :obj:`str`, optional
            Ignored; the help is always shown as RST text.
        """
        name = type(self).__name__
        # Only the Control panel section of the module docstring describes
        # the panel; the Sphinx include directives that end it are not help
        module_doc = inspect.getmodule(self).__doc__
        usage = module_doc[module_doc.find('Control panel\n'):module_doc.find('.. include')]
        text = f"{name}\n{'=' * len(name)}\n\n{inspect.cleandoc(type(self).__doc__)}\n\n" \
               f"{usage.strip()}\n"
        self.fv.show_help_text(name, text)

    def close(self):
        """
        Close the plugin.
        """
        self.fv.stop_local_plugin(self.chname, str(self))

    def start(self):
        """
        Called when the plugin is started.
        """
        pass

    def stop(self):
        """
        Called when the plugin is closed.
        """
        self.gui_up = False

    def __str__(self):
        return type(self).__name__.lower()


class Spec2dView(PypeItView):
    """
    Controls the display of a spec2d file made by ``pypeit_show_2dspec``.

    The display has up to five channels for one detector or mosaic: the
    processed science image (``sciimg``), the sky-subtracted image
    (``skysub``), the sky residuals (``sky_resid``), the full residuals after
    removing the objects too (``resid``), and optionally the mask bits
    (``MASK``).  The channels are locked together in pan and zoom.  The
    cursor readout shows the wavelength (and, optionally, the RMS of the
    wavelength solution) at the cursor.

    **Overlays**: the slit edges (green left, magenta right) with the slit
    IDs (aquamarine) and the slit-mask IDs (cyan), and the extracted object
    traces and names (orange; yellow for objects extracted at their
    slit-mask positions and light blue for manual extractions).  For files
    with many traces (e.g., fiber-fed IFUs), the traces are drawn only when
    the view is zoomed in enough to distinguish them; hover over a trace to
    see its name.

    **Channels**: add or remove each channel; the channel that holds this
    panel cannot be removed.

    **Options**, equivalent to the ``pypeit_show_2dspec`` options:

    - **Detector** (``--det``): the detector or mosaic to show; changing it
      shows the new detector at once.
    - **Wavelength RMS** (``--show_wave_rms``): show the RMS of the
      wavelength solution of the slit under the cursor.
    - **Ignore extraction mask** (``--ignore_extract_mask``): ignore the
      extraction mask in the sky-subtracted images.
    """
    script = 'pypeit_show_2dspec'

    def build_extra(self, vbox):
        """
        Add the Channels frame.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the frames.
        """
        data = self.state.data
        fr = Widgets.Frame('Channels')
        box = Widgets.VBox()
        self.w['channels'] = {}
        here = self.state.chnames[0] if len(self.state.chnames) > 0 else None
        for key, name in list(enumerate(spec2d_data.CHANNEL_NAMES)) + [('mask', 'mask')]:
            cb = Widgets.CheckBox(name)
            chname = data.channel_name(key)
            cb.set_state(chname in self.state.chnames)
            if chname == here:
                cb.set_enabled(False)
                cb.set_tooltip('This panel is on this channel, so it cannot be removed')
            else:
                cb.set_tooltip('Show the mask bit values' if key == 'mask'
                               else f'Show the {name} image')
            cb.add_callback('activated', self.toggle_channel_cb, key)
            box.add_widget(cb, stretch=0)
            self.w['channels'][key] = cb
        fr.set_widget(box)
        vbox.add_widget(fr, stretch=0)

    def build_options(self, vbox):
        """
        Add the detector and image options.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.

        Returns
        -------
        :obj:`bool`
            True, because options were added.
        """
        args = self.state.args
        detectors = self.state.options['detectors']
        hbox = Widgets.HBox()
        hbox.add_widget(Widgets.Label('Detector:'), stretch=0)
        combo = Widgets.ComboBox()
        for det in detectors:
            combo.append_text(det)
        combo.set_index(detectors.index(self.state.options['detname']))
        combo.add_callback('activated', lambda w, idx: self.show_cb())
        hbox.add_widget(combo, stretch=1)
        vbox.add_widget(hbox, stretch=0)
        self.w['det'] = combo

        for key, label, value, tip in (
                ('show_wave_rms', 'Wavelength RMS', args.show_wave_rms,
                 'Show the RMS of the wavelength solution in the cursor readout'),
                ('ignore_extract_mask', 'Ignore extraction mask', args.ignore_extract_mask,
                 'Ignore the extraction mask in the sky-subtracted images')):
            cb = Widgets.CheckBox(label)
            cb.set_state(value)
            cb.set_tooltip(tip)
            vbox.add_widget(cb, stretch=0)
            self.w[key] = cb
        return True

    def options_args(self, args):
        """
        Return the arguments with the detector, channels and image options set.

        Parameters
        ----------
        args : `argparse.Namespace`_
            A copy of the current arguments.

        Returns
        -------
        `argparse.Namespace`_
            The arguments to re-run ``show_2dspec`` with.
        """
        args.det = self.state.options['detectors'][self.w['det'].get_index()]
        shown = [key for key, cb in self.w['channels'].items()
                    if key != 'mask' and cb.get_state()]
        args.channels = None if len(shown) == len(spec2d_data.CHANNEL_NAMES) \
                            else ','.join(str(key) for key in shown)
        if not self.w['channels']['mask'].get_state():
            args.showmask = None
        elif args.showmask is None:
            args.showmask = []
        args.show_wave_rms = self.w['show_wave_rms'].get_state()
        args.ignore_extract_mask = self.w['ignore_extract_mask'].get_state()
        return args

    def toggle_channel_cb(self, w, state, key):
        """
        Callback of the channel check boxes: add or remove one channel.

        The other channels are not changed.

        Parameters
        ----------
        w : ``ginga.gw.Widgets.CheckBox``
            The check box.
        state : :obj:`bool`
            True to add the channel.
        key : :obj:`int`, :obj:`str`
            Index of the channel in
            :data:`~pypeit.display.spec2d_data.CHANNEL_NAMES`, or ``'mask'``.
        """
        data = self.state.data
        viewer = wrap_shell(self.fv)
        chname = data.channel_name(key)
        if not state:
            if chname in self.state.chnames:
                self.state.chnames.remove(chname)
            for overlay in self.state.overlays:
                if chname in overlay.chnames:
                    overlay.chnames.remove(chname)
            viewer.delete_channel(chname)
            return

        if key == 'mask' and data.showmask is None:
            data.showmask = []
        chan = data.make_channel(key)
        if chan is None:
            w.set_state(False)
            self.fv.show_error('The data needed to show this channel are not available.')
            return
        remote_handlers.show_channel(viewer, self.state, chan.name, chan.image, cuts=chan.cuts,
                                     overlays=remote_handlers.spec2d_overlays(chan))
        if len(self.state.chnames) > 1:
            # Match the pan and zoom of the channels already shown
            viewer.set_wcs_match(self.state.chnames[0], chnames=self.state.chnames)
            viewer.fit_channels([chan.name], fit=False)
        else:
            viewer.fit_channels([chan.name])
        self.fv.change_channel(chan.name)

    def start(self):
        """
        Called when the plugin is started.
        """
        self.fv.add_callback('delete-channel', self.delete_channel_cb)

    def stop(self):
        """
        Called when the plugin is closed.
        """
        self.fv.remove_callback('delete-channel', self.delete_channel_cb)
        super().stop()

    def delete_channel_cb(self, fv, channel):
        """
        Callback when a channel is deleted (e.g., by closing its tab): update
        the channel check boxes.

        Parameters
        ----------
        fv : ``ginga.rv.Control.GingaShell``
            The ginga reference viewer shell.
        channel : ``ginga.rv.Channel.Channel``
            The deleted channel.
        """
        if self.state is None or channel.name not in self.state.chnames:
            return
        self.state.chnames.remove(channel.name)
        if not self.gui_up:
            return
        for key, cb in self.w['channels'].items():
            if self.state.data.channel_name(key) == channel.name:
                cb.set_state(False)


class FlatsView(PypeItView):
    """
    Controls the display of a Flat calibration file made by
    ``pypeit_chk_flats``.

    Each flat-field image is shown in its own channel: e.g. the processed
    pixel flat (``pixelflat_raw``), its model (``pixelflat_model``), the
    normalized pixel flat (``pixelflat_norm``), the spatial and spectral
    illumination (``pixelflat_spat_illum``, ``pixelflat_spec_illum``), the fine
    correction (``pixelflat_finecorr``) and their illumflat counterparts.  The
    channels are locked together in pan and zoom.

    **Overlays**: the slit edges (green left, magenta right) and the slit IDs
    (aquamarine).  Slits masked in the flat-field calibration are not shown.

    **Options**, equivalent to the ``pypeit_chk_flats`` options:

    - **Flats** (``--type``): show the ``pixel`` flats, the ``illum`` flats,
      or ``all`` of them.
    """
    script = 'pypeit_chk_flats'
    flat_types = ('all', 'pixel', 'illum')
    """Values of the ``--type`` option."""

    def build_options(self, vbox):
        """
        Add the flat-type option.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.

        Returns
        -------
        :obj:`bool`
            True, because options were added.
        """
        hbox = Widgets.HBox()
        hbox.add_widget(Widgets.Label('Flats:'), stretch=0)
        combo = Widgets.ComboBox()
        for name in self.flat_types:
            combo.append_text(name)
        combo.set_index(self.flat_types.index(self.state.args.type))
        hbox.add_widget(combo, stretch=1)
        vbox.add_widget(hbox, stretch=0)
        self.w['type'] = combo
        return True

    def options_args(self, args):
        """
        Return the arguments with the flat type set.

        Parameters
        ----------
        args : `argparse.Namespace`_
            A copy of the current arguments.

        Returns
        -------
        `argparse.Namespace`_
            The arguments to re-run ``chk_flats`` with.
        """
        args.type = self.flat_types[self.w['type'].get_index()]
        return args


class EdgesView(PypeItView):
    """
    Controls the display of an Edges calibration file made by
    ``pypeit_chk_edges``.

    The display has two channels, locked together in pan and zoom: the trace
    image (``Trace Image``), typically a combination of dome flats, and the
    Sobel-filtered image used to detect the slit edges (``Sobel
    Filtered``).

    **Overlays**: the slit edges (green left, magenta right) and their IDs.
    For edges that have been synchronized into slits, the IDs are the slit
    IDs (aquamarine, with the slit-mask IDs in cyan); otherwise each edge has
    its own ID.  If the Slits file is found, its edges are shown instead of
    those in the Edges file.

    This display has no options.
    """
    script = 'pypeit_chk_edges'
    file_arg = 'trace_file'


class CalibView(PypeItView):
    """
    Controls the display of a single-image calibration file (e.g. Bias, Arc,
    Dark, Tiltimg or Alignment) made by ``pypeit_show_calib``.

    The calibration image is shown in a channel named after the file,
    optionally with its inverse variance (``-ivar``) and mask bits (``-mask``)
    in channels locked to it in pan and zoom.

    **Overlays**: if requested, the slit edges (green left, magenta right) and
    the slit IDs (aquamarine, with the slit-mask IDs in cyan).

    **Options**, equivalent to the ``pypeit_show_calib`` options:

    - **Inverse variance** (``--ivar``): add the inverse-variance channel.
    - **Mask** (``--mask``): add the mask-bits channel.
    - **Slits** (``--slits``): overlay the slit edges, if the Slits file is
      found in the calibration directory recorded in the file or in the
      directory of the file.
    """
    script = 'pypeit_show_calib'

    def build_options(self, vbox):
        """
        Add the channel and slit options.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.

        Returns
        -------
        :obj:`bool`
            True, because options were added.
        """
        args = self.state.args
        for key, label, tip in (
                ('ivar', 'Inverse variance', 'Add a channel with the inverse variance'),
                ('mask', 'Mask', 'Add a channel with the mask bits'),
                ('slits', 'Slits', 'Overlay the slit edges, if the Slits file is found')):
            cb = Widgets.CheckBox(label)
            cb.set_state(getattr(args, key))
            cb.set_tooltip(tip)
            vbox.add_widget(cb, stretch=0)
            self.w[key] = cb
        return True

    def options_args(self, args):
        """
        Return the arguments with the channel and slit options set.

        Parameters
        ----------
        args : `argparse.Namespace`_
            A copy of the current arguments.

        Returns
        -------
        `argparse.Namespace`_
            The arguments to re-run ``show_calib`` with.
        """
        for key in ('ivar', 'mask', 'slits'):
            setattr(args, key, self.w[key].get_state())
        return args


class TiltsView(PypeItView):
    """
    Controls the display of a Tilts calibration file made by
    ``pypeit_chk_tilts``.

    The Tiltimg image used to trace the arc-line tilts is shown in the
    ``Tilts`` channel, masked outside the slits.  The cursor readout shows
    the wavelength at the cursor, if the WaveCalib file is found.

    **Overlays**: the tilts, i.e. the good 2D tilt fits (blue), the pixels
    masked in the tracing (red), the pixels rejected in the 2D fit (yellow),
    optionally the pixels of the traced tilts (cyan), and a legend of these
    colors; and the slit edges and IDs.

    - **Traced tilt pixels** (``--show_traces``): mark every pixel of the
      traced tilts.  This can be slow to draw.

    This display has no other options.
    """
    script = 'pypeit_chk_tilts'

    def build_overlay_options(self, vbox):
        """
        Add the traced-tilts option.

        Parameters
        ----------
        vbox : ``ginga.gw.Widgets.VBox``
            Container for the widgets.
        """
        tilts = self.state.overlays_for(['Tilts'])
        if len(tilts) == 0:
            return
        cb = Widgets.CheckBox('Traced tilt pixels')
        cb.set_state(tilts[0].kwargs['points'])
        cb.set_tooltip('Show the pixels of the traced tilts (slow to draw)')
        cb.add_callback('activated', self.toggle_points_cb, tilts[0])
        vbox.add_widget(cb, stretch=0)
        self.w['show_traces'] = cb

    def toggle_points_cb(self, w, state, overlay):
        """
        Callback of the traced-tilts check box: redraw the tilts.

        Parameters
        ----------
        w : ``ginga.gw.Widgets.CheckBox``
            The check box.
        state : :obj:`bool`
            True to show the traced tilt pixels.
        overlay : :class:`~pypeit.display.remote_handlers.Overlay`
            The tilts overlay.
        """
        overlay.kwargs['points'] = state
        self.state.args.show_traces = state
        self.redraw_overlay(overlay)


class FileView(PypeItView):
    """
    Controls the displays made by ``pypeit_view_fits``,
    ``pypeit_show_pixflat``, ``pypeit_chk_scattlight`` and
    ``pypeit_chk_alignments``, which have no options in the panel.

    - ``pypeit_view_fits`` shows a raw image (or a processed one, with
      ``--proc``), optionally with its bad-pixel mask (``BPM``).
    - ``pypeit_show_pixflat`` shows each detector of an archived pixel-flat
      file in its own channel.
    - ``pypeit_chk_scattlight`` shows the scattered-light data, model and
      data-model residuals, locked together in pan and zoom, with the slit
      edges and IDs as overlays.
    - ``pypeit_chk_alignments`` shows the alignment image, with the alignment
      traces as an overlay.

    Use **Reload** to read the file again with the same options.
    """
    pass
