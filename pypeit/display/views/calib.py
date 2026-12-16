"""
Displays of the calibrations without a module of their own; see
``pypeit_show_calib``, ``pypeit_chk_alignments``, and
``pypeit_chk_scattlight``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from astropy.io import fits
from ginga.gw import Widgets

from pypeit import alignframe
from pypeit import log
from pypeit import PypeItError
from pypeit import scattlight
from pypeit import slittrace
from pypeit.display import display
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.slits import find_slits_file, read_slits, slit_overlay
from pypeit.display.viewer.state import Overlay, ViewState, display_view
from pypeit.images import buildimage
from pypeit.images import pypeitimage


def read_calib_image(calib_file, chk_version=True):
    """
    Read a single-image calibration file, e.g. a Bias or Arc file.

    The calibration class is identified by :func:`calib_class`.  If the class
    is unknown, or the file cannot be parsed
    with the current datamodel and ``chk_version`` is False, the first image
    extension is read directly.

    Parameters
    ----------
    calib_file : :obj:`str`, :class:`pathlib.Path`
        The calibration file.
    chk_version : :obj:`bool`, optional
        Require the datamodel version of the file to match the current one.

    Returns
    -------
    :obj:`dict`
        Dictionary with the ``image``, the inverse variance (``ivar``) and
        mask bits (``mask``), which are None if not available, and the
        calibration key and directory (``calib_key``, ``calib_dir``), which
        are None if unknown.
    """
    clsname = calib_class(calib_file)
    cls = None if not isinstance(clsname, str) else getattr(buildimage, clsname, None)
    if cls is not None and issubclass(cls, pypeitimage.PypeItCalibrationImage):
        try:
            calib = cls.from_file(calib_file, chk_version=chk_version)
        except (PypeItError, TypeError, ValueError, KeyError):
            # Files written by older versions of PypeIt can fail in several ways
            if chk_version:
                raise
            log.warning(f'Could not parse {calib_file} as a {clsname}; showing its first image.')
        else:
            return dict(
                image=calib.image, ivar=calib.ivar,
                mask=None if calib.fullmask is None else calib.fullmask.mask,
                calib_key=calib.calib_key, calib_dir=calib.calib_dir
            )
    with fits.open(calib_file) as hdu:
        images = [h.data for h in hdu if h.data is not None and h.data.ndim == 2]
    if len(images) == 0:
        raise PypeItError(f'{calib_file} has no image to show.')
    return dict(image=images[0], ivar=None, mask=None, calib_key=None, calib_dir=None)


def calib_class(calib_file):
    """
    Return the name of the class of the data in a calibration file.

    Calibrations with their own display (``EdgeTraceSet``, ``FlatImages``,
    and ``WaveTilts``) are identified by the ``DMODCLS`` keyword of any
    extension, because their files can start with the extensions of a nested
    data container (e.g., the ``TraceImage`` of an Edges file).  Other files
    are identified by the ``DMODCLS`` keyword of their first extension.

    Parameters
    ----------
    calib_file : :obj:`str`, :class:`pathlib.Path`
        The calibration file.

    Returns
    -------
    :obj:`str`
        The class name (e.g., ``'ArcImage'`` or ``'EdgeTraceSet'``), or None
        if not available.
    """
    with fits.open(calib_file) as hdu:
        if len(hdu) < 2:
            return None
        first = hdu[1].header.get('DMODCLS')
        for h in hdu[1:]:
            clsname = h.header.get('DMODCLS')
            if clsname in ['EdgeTraceSet', 'FlatImages', 'WaveTilts']:
                return clsname
        return first


def show_calib(fv, args, job):
    """
    Show a calibration file.

    Handler for ``pypeit_show_calib``; see
    :class:`~pypeit.scripts.show_calib.ShowCalib` for the arguments.

    Only single-image calibration files (e.g. Bias, Arc, Dark, Tiltimg or
    Alignment) are shown; their display is controlled by the ``CalibView``
    plugin.  Edges, Flat, and Tilts files have their own scripts
    (``pypeit_chk_edges``, ``pypeit_chk_flats``, and ``pypeit_chk_tilts``).

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_show_calib``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised for an Edges, Flat, or Tilts file, naming the script that
        shows it.
    """
    other = {
        'EdgeTraceSet': ('Edges', 'pypeit_chk_edges'), 'FlatImages': ('Flat', 'pypeit_chk_flats'),
        'WaveTilts': ('Tilts', 'pypeit_chk_tilts')
    }.get(calib_class(args.file))
    if other is not None:
        raise PypeItError(
            f'{Path(args.file).name} is a{"n" if other[0] == "Edges" else ""} {other[0]} file; '
            f'pypeit_show_calib only shows single-image calibrations.  Use {other[1]}.'
        )

    chk_version = not args.try_old
    calib = read_calib_image(args.file, chk_version=chk_version)
    job.check_cancel()

    state = ViewState('show_calib', args, args.file)
    if args.slits:
        slits_file = find_slits_file(
            calib['calib_key'], calib['calib_dir'], Path(args.file).parent
        )
        slits = read_slits(slits_file, chk_version=chk_version)
        if slits is not None:
            overlay, state.slits = slit_overlay(slits, shape=calib['image'].shape)
            if overlay is not None:
                state.overlays.append(overlay)

    stem = Path(args.file).name.split('.')[0]
    keys = ['Slit edges']
    channels = [dict(image=calib['image'], chname=stem, cuts=None, overlays=keys)]
    if args.ivar:
        if calib['ivar'] is None:
            log.warning(f'{args.file} has no inverse variance image.')
        else:
            channels.append(
                dict(image=calib['ivar'], chname=f'{stem}-ivar', cuts=None, overlays=keys)
            )
    if args.mask:
        if calib['mask'] is None:
            log.warning(f'{args.file} has no mask.')
        else:
            channels.append(
                dict(image=calib['mask'], chname=f'{stem}-mask', cuts=None, overlays=keys)
            )
    display_view(fv, job, state, channels, plugin_name='CalibView')


def chk_alignments(fv, args, job):
    """
    Show the alignment image with the alignment traces.

    Handler for ``pypeit_chk_alignments``; see
    :class:`~pypeit.scripts.chk_alignments.ChkAlignments` for the arguments.
    The display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_alignments``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    alignments = alignframe.Alignments.from_file(args.file, chk_version=not args.try_old)
    job.check_cancel()

    state = ViewState('chk_alignments', args, args.file)
    # Show the traces of all the slits together
    traces = alignments.traces.reshape(alignments.traces.shape[0], -1)
    state.overlays.append(
        Overlay('Alignment traces', 'pypeit_alignments', display.show_trace, trace=traces)
    )
    channels = [
        dict(image=alignments.alignframe, chname=args.chname, overlays=['Alignment traces'])
    ]
    display_view(fv, job, state, channels, plugin_name='FileView')


def chk_scattlight(fv, args, job):
    """
    Show the scattered-light data, model and residuals.

    Handler for ``pypeit_chk_scattlight``; see
    :class:`~pypeit.scripts.chk_scattlight.ChkScattLight` for the arguments.
    The display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : :class:`argparse.Namespace`
        Arguments parsed by ``pypeit_chk_scattlight``.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    if args.spec2d is not None:
        raise PypeItError('Displaying the spec2d scattered light is not currently supported.')
    chk_version = not args.try_old
    model = scattlight.ScatteredLight.from_file(args.file, chk_version=chk_version)
    slits = slittrace.SlitTraceSet.from_file(args.slits, chk_version=chk_version)
    images = model.ginga_products(slits=slits, mask=args.mask)
    job.check_cancel()

    state = ViewState('chk_scattlight', args, args.file)
    overlay, state.slits = slit_overlay(slits)
    if overlay is not None:
        state.overlays.append(overlay)
    channels = [
        dict(image=img, chname=chname, cuts=cuts, overlays=['Slit edges'])
        for img, chname, cuts in images
    ]
    display_view(fv, job, state, channels, plugin_name='FileView')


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
            ('slits', 'Slits', 'Overlay the slit edges, if the Slits file is found')
        ):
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
        args : :class:`argparse.Namespace`
            A copy of the current arguments.

        Returns
        -------
        :class:`argparse.Namespace`
            The arguments to re-run ``show_calib`` with.
        """
        for key in ('ivar', 'mask', 'slits'):
            setattr(args, key, self.w[key].get_state())
        return args
