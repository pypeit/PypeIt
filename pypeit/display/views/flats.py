"""
Display of the flat-field images; see ``pypeit_chk_flats``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from ginga.gw import Widgets

from pypeit import flatfield
from pypeit import PypeItError
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.slits import find_slits_file, read_slits, slit_overlay
from pypeit.display.viewer.state import ViewState, display_view


def chk_flats(fv, args, job):
    """
    Show the images in a flat-field calibration file.

    Handler for ``pypeit_chk_flats``; see
    :class:`~pypeit.scripts.chk_flats.ChkFlats` for the arguments.  The
    display is controlled by the ``FlatsView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_flats``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    chk_version = not args.try_old
    flats = flatfield.FlatImages.from_file(args.file, chk_version=chk_version)
    slits_file = find_slits_file(flats.calib_key, flats.calib_dir, Path(args.file).parent)
    slits = read_slits(slits_file, chk_version=chk_version)
    job.check_cancel()
    images, slits, waveimg = flats.ginga_products(
        frametype=args.type, slits=slits, chk_version=chk_version
    )
    if len(images) == 0:
        raise PypeItError(f'{args.file} has no {args.type} flat-field images to show.')

    state = ViewState('chk_flats', args, args.file)
    state.waveimg = waveimg
    if slits is not None:
        overlay, state.slits = slit_overlay(slits, shape=images[0][0].shape)
        if overlay is not None:
            state.overlays.append(overlay)
    channels = [
        dict(image=img, chname=chname, cuts=cuts, overlays=['Slit edges'])
        for img, chname, cuts in images
    ]
    display_view(fv, job, state, channels, plugin_name='FlatsView')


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
        args : :class:`argparse.Namespace`
            A copy of the current arguments.

        Returns
        -------
        :class:`argparse.Namespace`
            The arguments to re-run ``chk_flats`` with.
        """
        args.type = self.flat_types[self.w['type'].get_index()]
        return args
