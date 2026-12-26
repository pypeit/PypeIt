"""
Display of the arc-line tilts; see ``pypeit_chk_tilts``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from ginga.gw import Widgets

from pypeit import wavetilts
from pypeit.display import display
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.slits import SlitTable
from pypeit.display.viewer.state import Overlay, ViewState, display_view


def chk_tilts(fv, args, job):
    """
    Show the tilt image with the traced and fitted arc-line tilts.

    Handler for ``pypeit_chk_tilts``; see
    :class:`~pypeit.scripts.chk_tilts.ChkTilts` for the arguments.  The
    display is controlled by the ``TiltsView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_tilts``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    chk_version = not args.try_old
    tilts = wavetilts.WaveTilts.from_file(args.file, chk_version=chk_version)
    data = tilts.ginga_products(calib_dir=Path(args.file).parent, chk_version=chk_version)
    job.check_cancel()

    state = ViewState('chk_tilts', args, args.file)
    state.waveimg = data.waveimg
    state.overlays.append(
        Overlay(
            'Tilts', 'pypeit_tilts', display.show_tilts, tilt_traces=tilts.tilt_traces,
            points=args.show_traces
        )
    )
    if data.left is not None:
        state.overlays.append(
            Overlay(
                'Slit edges', 'pypeit_slits', display.show_slits, left=data.left,
                right=data.right, slit_ids=data.slit_ids
            )
        )
        if data.left.shape[1] > 0:
            state.slits = SlitTable(data.left, data.right, slit_ids=data.slit_ids)
    channels = [
        dict(image=data.image, chname='Tilts', cuts=data.cuts, overlays=['Tilts', 'Slit edges'])
    ]
    display_view(fv, job, state, channels, plugin_name='TiltsView')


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
        overlay : :class:`~pypeit.display.viewer.state.Overlay`
            The tilts overlay.
        """
        overlay.kwargs['points'] = state
        self.state.args.show_traces = state
        self.redraw_overlay(overlay)
