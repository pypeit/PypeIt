"""
Command handlers run by the :class:`~pypeit.display.pypeit_remote.PypeItRemote`
ginga plugin.

Each handler runs one PypeIt display command inside the PypeIt viewer.  It is
called on a ginga worker thread as ``handler(fv, args, job)``, where ``fv`` is
the ginga reference viewer shell, ``args`` is the `argparse.Namespace`_ parsed
by the script that sent the command, and ``job`` is the
:class:`~pypeit.display.remote_jobs.RemoteJob` running it.

A handler must:

    - do file I/O and computation directly, on the worker thread;
    - make every change to the viewer through ``fv.gui_call``;
    - call ``job.check_cancel()`` between steps so that a newer command can
      supersede it;
    - raise :class:`~pypeit.PypeItError` for errors the user should see in the
      terminal.

Warnings logged with the PypeIt logger by the worker thread are reported to
the script that sent the command.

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
from pathlib import Path

import numpy as np

from astropy.io import fits

from pypeit import alignframe
from pypeit import edgetrace
from pypeit import flatfield
from pypeit import scattlight
from pypeit import log
from pypeit import PypeItError
from pypeit import slittrace
from pypeit import wavetilts
from pypeit.images import buildimage
from pypeit.images import pypeitimage
from pypeit.display import display
from pypeit.display import image_data
from pypeit.display import spec2d_data
from pypeit.display.viewer import wrap_shell


def get_handlers():
    """
    Return the command handlers known to the ``PypeItRemote`` plugin.

    The command names match the names used by the scripts that send them
    (e.g., ``'show_2dspec'`` for ``pypeit_show_2dspec``).  The ``'debug'``
    command shows the displays recorded by the reduction code (see
    :func:`pypeit.display.display.show`).

    Returns
    -------
    :obj:`dict`
        Handler functions keyed by command name.
    """
    return {
        'chk_alignments': chk_alignments, 'chk_edges': chk_edges, 'chk_flats': chk_flats,
        'show_1dspec': show_1dspec,
        'show_2dspec': show_2dspec, 'show_calib': show_calib, 'chk_tilts': chk_tilts,
        'view_fits': view_fits, 'show_pixflat': show_pixflat, 'chk_scattlight': chk_scattlight,
        'debug': debug
    }


# ----------------------------------------------------------------------
# What a command displayed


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
        viewer : :class:`~pypeit.display.viewer.GingaShellViewer`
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
        display.clear_overlays(ch, self.tag)


class ViewState:
    """
    What a command displayed, handed to the view plugin that controls it.

    Parameters
    ----------
    command : :obj:`str`
        Name of the command; used to re-run it.
    args : `argparse.Namespace`_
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


class SlitTable:
    r"""
    The slits listed in the slit table of a view plugin.

    Parameters
    ----------
    left, right : `numpy.ndarray`_
        Left and right edges of the slits, exactly as drawn, with shape
        :math:`(N_{\rm spec}, N_{\rm slits})`.
    slit_ids : array-like, optional
        Slit (or order) IDs.  If None, the slits are numbered from 0.
    maskdef_ids : array-like, optional
        Slit-mask design IDs.  Ignored if None or of the wrong length.
    id_name : :obj:`str`, optional
        What the IDs are, e.g. ``'Slit'`` or ``'Order'``.
    """
    def __init__(self, left, right, slit_ids=None, maskdef_ids=None, id_name='Slit'):
        self.left = np.atleast_2d(np.asarray(left, dtype=float).T).T
        self.right = np.atleast_2d(np.asarray(right, dtype=float).T).T
        if self.left.shape != self.right.shape:
            raise PypeItError('The left and right slit edges must have the same shape.')
        nslits = self.left.shape[1]
        self.ids = np.arange(nslits) if slit_ids is None else np.atleast_1d(slit_ids)
        _maskdef = None if maskdef_ids is None else np.atleast_1d(maskdef_ids)
        self.maskdef_ids = _maskdef if _maskdef is not None and _maskdef.size == nslits else None
        self.id_name = id_name

    @property
    def nslits(self):
        """Number of slits."""
        return self.left.shape[1]

    def rows(self):
        """
        Describe each slit for the table.

        Returns
        -------
        :obj:`list`
            One dictionary per slit, with its index in the table
            (``index``), its ``id``, its ``maskdef_id`` (None if unknown), and
            its spatial center (``center``) and width (``width``) at the middle
            of the spectral range, in pixels.
        """
        mid = self.left.shape[0] // 2
        rows = []
        for i in range(self.nslits):
            maskdef_id = None if self.maskdef_ids is None else self.maskdef_ids[i]
            rows.append(dict(
                index=i, id=_as_scalar(self.ids[i]),
                maskdef_id=None if maskdef_id is None else _as_scalar(maskdef_id),
                center=float(0.5*(self.left[mid,i] + self.right[mid,i])),
                width=float(self.right[mid,i] - self.left[mid,i])
            ))
        return rows

    def position(self, index, spec=None):
        """
        Return the spatial center and width of a slit at a spectral position.

        Parameters
        ----------
        index : :obj:`int`
            Index of the slit in the table.
        spec : :obj:`float`, optional
            Spectral position (pixel).  If None or outside the spectral range,
            use the middle of the spectral range.

        Returns
        -------
        :obj:`tuple`
            The spatial center, the spectral position used (``spec`` itself,
            if it is within the spectral range), and the width of the slit,
            in pixels.  The center and width are those at the nearest
            spectral row.
        """
        nspec = self.left.shape[0]
        if spec is None or not 0 <= spec <= nspec - 1:
            spec = float(nspec // 2)
        row = int(np.round(spec))
        left, right = self.left[row,index], self.right[row,index]
        return float(0.5*(left + right)), float(spec), float(right - left)

    def max_width(self):
        """
        Return the width of the widest slit at the middle of the spectral
        range, in pixels.
        """
        mid = self.left.shape[0] // 2
        return float(np.max(self.right[mid] - self.left[mid]))


def _as_scalar(value):
    """Convert a numpy scalar to a python scalar for display in a table."""
    return value.item() if isinstance(value, np.generic) else value


def _registered_views(fv):
    """
    Return the list of displays known to the ``PypeItRemote`` plugin.

    Displays whose channels have all been deleted are forgotten.
    """
    try:
        views = fv.gpmon.get_plugin('PypeItRemote').views
    except (AttributeError, KeyError):
        return []
    views[:] = [state for state in views
                    if any(fv.has_channel(chname) for chname in state.chnames)]
    return views


def channel_suffix(fv, args, command, path, names):
    """
    Select the suffix for the channel names of a new display.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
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
    args : `argparse.Namespace`_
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
    viewer : :class:`~pypeit.display.viewer.GingaShellViewer`
        The viewer.
    state : :class:`ViewState`
        The display the channel belongs to; provides the wavelength and RMS
        images for the cursor readout.
    chname : :obj:`str`
        Name of the channel.
    image : `numpy.ndarray`_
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
        display.show_image(image, chname=chname, waveimg=state.waveimg, rms_img=state.rms_img,
                           cuts=cuts, viewer=viewer)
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
    viewer.fit_channels(chnames)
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
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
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
        state.suffix = fv.gui_call(channel_suffix, fv, state.args, state.command, state.path,
                                   names)
    chnames = [f'{name}{state.suffix}' for name in names]
    fv.gui_call(prepare_display, fv, state.args, chnames)
    viewer = wrap_shell(fv)
    state.chnames = []
    for channel, chname in zip(channels, chnames):
        job.check_cancel()
        fv.gui_call(show_channel, viewer, state, chname, channel['image'],
                    cuts=channel.get('cuts'), overlays=channel.get('overlays'))
    fv.gui_call(finish_display, fv, state, plugin_name=plugin_name, link=link)


# ----------------------------------------------------------------------
# Slits


def find_slits_file(calib_key, calib_dir, directory):
    """
    Find the slits file associated with a calibration.

    The default slits file name is looked for first in the calibration
    directory recorded in the calibration file, and then in ``directory``,
    which allows for calibrations that were moved after they were made.

    Parameters
    ----------
    calib_key : :obj:`str`
        Calibration key, e.g. ``A_0_DET01``.  If None, no file is looked for.
    calib_dir : :obj:`str`
        Calibration directory recorded in the calibration file.  Can be None.
    directory : `Path`_
        Directory of the calibration file being shown.

    Returns
    -------
    `Path`_
        The slits file, or None if it was not found.  A warning is logged if
        it was not found.
    """
    if calib_key is None:
        log.warning('Calibration key unknown; cannot find the slits file.')
        return None
    directories = [directory] if calib_dir is None else [calib_dir, directory]
    candidates = [
        slittrace.SlitTraceSet.construct_file_name(calib_key, calib_dir=d) for d in directories
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    log.warning(
        'Could not find the slits file; looked for: '
        f'{", ".join(str(c) for c in candidates)}.  Slit edges will not be shown.'
    )
    return None


def read_slits(slits_file, chk_version=True):
    """
    Read a slits file to overlay on a display, if possible.

    Parameters
    ----------
    slits_file : `Path`_
        The slits file.  If None, nothing is read.
    chk_version : :obj:`bool`, optional
        Perform strict version checking when reading the file.

    Returns
    -------
    :class:`~pypeit.slittrace.SlitTraceSet`
        The slits, or None if ``slits_file`` is None or the file could not be
        read.  A warning is logged if the file could not be read.
    """
    if slits_file is None:
        return None
    try:
        return slittrace.SlitTraceSet.from_file(slits_file, chk_version=chk_version)
    except (PypeItError, OSError, TypeError, ValueError, KeyError) as e:
        # Files written by older versions of PypeIt can fail in several ways
        log.warning(f'Could not read {slits_file}; slit edges will not be shown.  ({e})')
        return None


def slit_overlay(slits, shape=None):
    """
    Return the overlay and slit table for the unmasked slits of a
    :class:`~pypeit.slittrace.SlitTraceSet`.

    Parameters
    ----------
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
        The slits.
    shape : :obj:`tuple`, optional
        Shape of the image the slits are drawn on.  If its binning differs
        from that of the slits, the edges are rescaled to it.

    Returns
    -------
    :obj:`tuple`
        The :class:`Overlay` of the slit edges and IDs and the
        :class:`SlitTable`; both are None if there are no unmasked slits.
    """
    left, right, mask = slits.select_edges()
    gpm = mask == 0
    if not np.any(gpm):
        log.warning('All slits are masked; no slit edges are shown.')
        return None, None
    left, right = left[:,gpm], right[:,gpm]
    if shape is not None and shape != (slits.nspec, slits.nspat):
        # Rescale the edges to the binning of the image
        spec_fac, spat_fac = shape[0] / slits.nspec, shape[1] / slits.nspat
        spec = np.arange(shape[0], dtype=float) / spec_fac
        left = np.stack([np.interp(spec, np.arange(slits.nspec), left[:,i]) * spat_fac
                         for i in range(left.shape[1])], axis=1)
        right = np.stack([np.interp(spec, np.arange(slits.nspec), right[:,i]) * spat_fac
                          for i in range(right.shape[1])], axis=1)
    ids = slits.slitord_id[gpm]
    maskdef_ids = None if slits.maskdef_id is None else slits.maskdef_id[gpm]
    overlay = Overlay('Slit edges', 'pypeit_slits', display.show_slits, left=left, right=right,
                      slit_ids=ids, maskdef_ids=maskdef_ids)
    table = SlitTable(left, right, slit_ids=ids, maskdef_ids=maskdef_ids,
                      id_name='Order' if slits.pypeline == 'Echelle' else 'Slit')
    return overlay, table


# ----------------------------------------------------------------------
# Handlers


def debug(fv, args, job):
    """
    Show the displays recorded by the reduction code in another process.

    Handler for :func:`pypeit.display.display.show`; the arguments are the
    file written by :func:`~pypeit.display.display.write_recorded`
    (``manifest``), whether to wait for the user to press **Continue**
    (``wait``), and what the user is asked to check (``message``).

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        The arguments.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    fv.gui_call(_replay, fv, args.manifest)
    if args.wait:
        job.wait_for_user(message='press Continue to let PypeIt continue'
                                  if args.message is None else args.message)


def _replay(fv, manifest):
    """Show recorded displays; see :func:`debug`.  GUI thread."""
    viewer = wrap_shell(fv)
    chnames = display.replay_recorded(viewer, manifest)
    viewer.fit_channels(chnames)
    if len(chnames) > 0:
        fv.change_channel(chnames[0])


def spec1d_extension(file, exten=1, obj=None, extract='OPT'):
    """
    Select the spectrum to show from a spec1d file.

    Only the FITS headers and column names are read.

    Parameters
    ----------
    file : :obj:`str`, `Path`_
        The spec1d file.
    exten : :obj:`int`, optional
        1-based number of the spectrum to show.  Ignored if ``obj`` is
        provided.
    obj : :obj:`str`, optional
        Name of the spectrum to show, e.g. ``SPAT0424-SLIT0000-DET01``.
    extract : :obj:`str`, optional
        Extraction to show, ``'OPT'`` or ``'BOX'``.

    Returns
    -------
    :obj:`int`
        0-based index of the spectrum among the spectra in the file.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised if the spectrum does not exist or does not have the requested
        extraction.
    """
    names, has_opt = [], []
    with fits.open(file) as hdu:
        for h in hdu[1:]:
            if h.header.get('DMODCLS') != 'SpecObj':
                continue
            names.append(h.header.get('NAME', h.name))
            has_opt.append(isinstance(h, fits.BinTableHDU) and 'OPT_WAVE' in h.columns.names)
    nspec = len(names)
    if obj is None:
        indx = exten - 1
        if indx < 0 or indx >= nspec:
            raise PypeItError(f'Extension {exten} is not available; the file has {nspec} spectra.')
    else:
        if obj not in names:
            raise PypeItError(f'No spectrum named {obj}; use --list to see the names.')
        indx = names.index(obj)
    if extract == 'OPT' and not has_opt[indx]:
        raise PypeItError('Spectrum not extracted with OPT.  Try --extract BOX')
    return indx


def _start_spec1dview(fv, args, filename, params):
    """
    Select the channel for a 1D spectrum and start the Spec1dView plugin on it.

    GUI thread; see :func:`show_1dspec`.

    Returns
    -------
    :obj:`str`
        The name of the channel.
    """
    viewer = wrap_shell(fv)
    plname = 'Spec1dView'
    if getattr(args, 'clear', True):
        viewer.clear_all()
    chname = args.chname
    if chname is None:
        channels = {}
        for name in viewer.channel_names():
            try:
                plugin = fv.get_channel(name).opmon.get_plugin(plname)
            except KeyError:
                plugin = None
            channels[name] = getattr(plugin, 'filepath', None)
        chname = display.spec1d_channel_name(filename, channels)
    channel = viewer.channel(chname)
    fv.call_local_plugin_method(chname, plname, 'set_params', [], params)
    if not channel.opmon.is_active(plname):
        fv.start_local_plugin(chname, plname)
    fv.change_channel(chname)
    return chname


def show_1dspec(fv, args, job):
    """
    Show a spectrum from a spec1d (or OneSpec) file with the Spec1dView
    plugin.

    Handler for ``pypeit_show_1dspec``; see
    :class:`~pypeit.scripts.show_1dspec.Show1DSpec` for the arguments.  Each
    file is shown in its own channel, named after the file; showing a file
    again reuses its channel.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_show_1dspec``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    from pypeit import onespec
    if onespec.is_onespec_file(args.file):
        if args.obj is not None or args.exten != 1:
            log.warning('The file contains a single spectrum; ignoring --exten/--obj.')
        params = dict(ext=0, masked=args.masked)
    else:
        indx = spec1d_extension(args.file, exten=args.exten, obj=args.obj, extract=args.extract)
        params = dict(ext=indx, extraction=args.extract, masked=args.masked, fluxed=args.flux)
    job.check_cancel()
    chname = fv.gui_call(_start_spec1dview, fv, args, args.file, params)
    job.check_cancel()
    fv.load_file(args.file, chname=chname, wait=True)


def show_2dspec(fv, args, job):
    """
    Show the images in a spec2d file, with the slit edges and object traces.

    Handler for ``pypeit_show_2dspec``; see
    :class:`~pypeit.scripts.show_2dspec.Show2DSpec` for the arguments.  The
    display is controlled by the ``Spec2dView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_show_2dspec``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    channels = None if args.channels is None \
                    else [int(item) for item in str(args.channels).split(',')]
    data = spec2d_data.load_spec2d_display(
        args.file, det=args.det, channels=channels, prefix=args.prefix, showmask=args.showmask,
        removetrace=args.removetrace, ignore_extract_mask=args.ignore_extract_mask,
        spat_id=args.spat_id, maskID=args.maskID, try_old=args.try_old,
        show_wave_rms=args.show_wave_rms
    )
    job.check_cancel()

    # The mask channel goes last, so that the Spec2dView plugin is on an
    # image channel
    data.channels.sort(key=lambda chan: chan.key == 'mask')
    state = spec2d_state(args, data)
    names = [chan.name for chan in data.channels]
    state.suffix = fv.gui_call(channel_suffix, fv, args, 'show_2dspec', state.path, names)
    # The view plugin adds channels with the same suffix
    data.set_suffix(state.suffix)
    channels = [dict(chname=name, image=chan.image, cuts=chan.cuts,
                     overlays=spec2d_overlays(chan))
                for name, chan in zip(names, data.channels)]
    display_view(fv, job, state, channels, plugin_name='Spec2dView')


def spec2d_state(args, data):
    """
    Construct the display state of a spec2d file.

    Parameters
    ----------
    args : `argparse.Namespace`_
        Arguments of ``pypeit_show_2dspec``.
    data : :class:`~pypeit.display.spec2d_data.Spec2DDisplay`
        The data to show.

    Returns
    -------
    :class:`ViewState`
        The display state, without channels.
    """
    state = ViewState('show_2dspec', args, data.file)
    state.data = data
    state.waveimg = data.waveimg
    state.rms_img = data.rms_img
    state.options = dict(detname=data.detname, detectors=data.detnames)
    if data.left is not None:
        state.overlays.append(Overlay(
            'Slit edges', 'pypeit_slits', display.show_slits, left=data.left, right=data.right,
            slit_ids=data.slit_ids, maskdef_ids=data.maskdef_ids
        ))
        if data.left.shape[1] > 0:
            state.slits = SlitTable(data.left, data.right, slit_ids=data.slit_ids,
                                    maskdef_ids=data.maskdef_ids, id_name=data.id_name)
    if data.traces is not None:
        state.overlays.append(Overlay(
            'Object traces', 'pypeit_traces', display.show_trace, trace=data.traces,
            trc_name=data.trace_names, maskdef_extr=data.maskdef_extract,
            manual_extr=data.manual_extract
        ))
    return state


def spec2d_overlays(chan):
    """
    Return the names of the overlays drawn on a channel of a spec2d display.

    Parameters
    ----------
    chan : :class:`~pypeit.display.spec2d_data.ChannelImage`
        The channel.

    Returns
    -------
    :obj:`list`
        The overlay names.
    """
    return (['Slit edges'] if chan.show_slits else []) \
                + (['Object traces'] if chan.show_traces else [])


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
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_chk_flats``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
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
    channels = [dict(image=img, chname=chname, cuts=cuts, overlays=['Slit edges'])
                for img, chname, cuts in images]
    display_view(fv, job, state, channels, plugin_name='FlatsView')


def chk_edges(fv, args, job):
    """
    Show the trace image and the slit-edge traces in an edges calibration
    file.

    Handler for ``pypeit_chk_edges``; see
    :class:`~pypeit.scripts.chk_edges.ChkEdges` for the arguments.  The
    display is controlled by the ``EdgesView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_chk_edges``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    chk_version = not args.try_old
    edges = edgetrace.EdgeTraceSet.from_file(args.trace_file, chk_version=chk_version)

    # Use the slits file provided, or else look for the default one
    slits_file = None if getattr(args, 'slits_file', None) is None else Path(args.slits_file)
    if slits_file is not None and not slits_file.exists():
        log.warning(f'{slits_file} does not exist!')
        slits_file = None
    if slits_file is None:
        slits_file = find_slits_file(
            edges.traceimg.calib_key, edges.traceimg.calib_dir, Path(args.trace_file).parent
        )
    slits = read_slits(slits_file, chk_version=chk_version)

    job.check_cancel()
    images, slit_kwargs = edges.ginga_products(thin=10, slits=slits)
    state = ViewState('chk_edges', args, args.trace_file)
    if slit_kwargs is not None:
        state.overlays.append(Overlay('Slit edges', 'pypeit_slits', display.show_slits,
                                      **slit_kwargs))
        if slit_kwargs['synced'] and slit_kwargs['left'].shape[1] > 0:
            id_name = 'Order' if slits is not None and slits.pypeline == 'Echelle' else 'Slit'
            state.slits = SlitTable(slit_kwargs['left'], slit_kwargs['right'],
                                    slit_ids=slit_kwargs.get('slit_ids'),
                                    maskdef_ids=slit_kwargs.get('maskdef_ids'),
                                    id_name=id_name)
    channels = [dict(image=img, chname=chname, cuts=None, overlays=['Slit edges'])
                for img, chname in images]
    display_view(fv, job, state, channels, plugin_name='EdgesView')


def read_calib_image(calib_file, chk_version=True):
    """
    Read a single-image calibration file, e.g. a Bias or Arc file.

    The calibration class is identified by :func:`calib_class`.  If the class
    is unknown, or the file cannot be parsed
    with the current datamodel and ``chk_version`` is False, the first image
    extension is read directly.

    Parameters
    ----------
    calib_file : :obj:`str`, `Path`_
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
    cls = getattr(buildimage, clsname, None) if isinstance(clsname, str) else None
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
    calib_file : :obj:`str`, `Path`_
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
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_show_calib``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.

    Raises
    ------
    :class:`~pypeit.PypeItError`
        Raised for an Edges, Flat, or Tilts file, naming the script that
        shows it.
    """
    other = {'EdgeTraceSet': ('Edges', 'pypeit_chk_edges'),
             'FlatImages': ('Flat', 'pypeit_chk_flats'),
             'WaveTilts': ('Tilts', 'pypeit_chk_tilts')}.get(calib_class(args.file))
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
        slits_file = find_slits_file(calib['calib_key'], calib['calib_dir'],
                                     Path(args.file).parent)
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
            channels.append(dict(image=calib['ivar'], chname=f'{stem}-ivar', cuts=None,
                                 overlays=keys))
    if args.mask:
        if calib['mask'] is None:
            log.warning(f'{args.file} has no mask.')
        else:
            channels.append(dict(image=calib['mask'], chname=f'{stem}-mask', cuts=None,
                                 overlays=keys))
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
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_chk_alignments``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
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
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_chk_tilts``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    chk_version = not args.try_old
    tilts = wavetilts.WaveTilts.from_file(args.file, chk_version=chk_version)
    data = tilts.ginga_products(calib_dir=Path(args.file).parent, chk_version=chk_version)
    job.check_cancel()

    state = ViewState('chk_tilts', args, args.file)
    state.waveimg = data.waveimg
    state.overlays.append(Overlay('Tilts', 'pypeit_tilts', display.show_tilts,
                                  tilt_traces=tilts.tilt_traces, points=args.show_traces))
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


def view_fits(fv, args, job):
    """
    Show a raw or processed image.

    Handler for ``pypeit_view_fits``; see
    :class:`~pypeit.scripts.view_fits.ViewFits` for the arguments.  The
    display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_view_fits``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    images = image_data.view_fits_images(args)
    job.check_cancel()
    state = ViewState('view_fits', args, args.file)
    channels = [dict(image=img, chname=chname) for img, chname in images]
    display_view(fv, job, state, channels, plugin_name='FileView')


def show_pixflat(fv, args, job):
    """
    Show the detector images in an archived pixel-flat file.

    Handler for ``pypeit_show_pixflat``; see
    :class:`~pypeit.scripts.show_pixflat.ShowPixFlat` for the arguments.
    The display is controlled by the ``FileView`` plugin.

    Parameters
    ----------
    fv : ``ginga.rv.Control.GingaShell``
        The ginga reference viewer shell.
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_show_pixflat``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
        The job running the command.
    """
    images = image_data.pixflat_images(args.file, det=args.det)
    job.check_cancel()
    state = ViewState('show_pixflat', args, args.file)
    channels = [dict(image=img, chname=chname, cuts=(0.9, 1.1)) for img, chname in images]
    # The detectors can have different shapes, so the channels are not linked
    display_view(fv, job, state, channels, plugin_name='FileView', link=False)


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
    args : `argparse.Namespace`_
        Arguments parsed by ``pypeit_chk_scattlight``.
    job : :class:`~pypeit.display.remote_jobs.RemoteJob`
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
    channels = [dict(image=img, chname=chname, cuts=cuts, overlays=['Slit edges'])
                for img, chname, cuts in images]
    display_view(fv, job, state, channels, plugin_name='FileView')
