"""
Module for ginga routines.  Mainly for debugging

All displays are shown in the PypeIt viewer (see :mod:`pypeit.display.viewer`).
The ``show_*`` functions add images and overlays to the viewer; call
:func:`show` to raise the viewer window and wait for the user to press
**Continue** before continuing.

The PypeIt viewer usually runs in its own process.  In any other process, the
``show_*`` functions only record what is to be displayed, returning stand-ins
for the viewer and its channels (:class:`RecordingViewer` and
:class:`RecordedChannel`) that can be passed to the other ``show_*``
functions as usual.  :func:`show` then sends the recorded displays to the
viewer (starting it if needed): the images and overlays are written to
temporary files that the viewer reads (see :func:`write_recorded` and
:func:`replay_recorded`).

.. include:: ../include/links.rst

"""
import atexit
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
from IPython import embed

# A note from ejeschke on how to use the canvas add command in ginga: https://github.com/ejeschke/ginga/issues/720
# c
# The add() command can add any of the shape types that are defined under ginga.canvas.types. The good part is that if you
# go to that directory in the ginga source tree (ginga/canvas/types) and browse the source, you will find a parameter
# description table at the beginning of each type definition, describing each parameter in the type and what it is for.
# Most of the standard geometric types are in basic.py and there are specialized ones in utils.py, astro.py and layer.py. Looking at
# the classes will also tell you which parameters are positional and which are keyword.

from pypeit import log
from pypeit import PypeItError
from pypeit import io
import pypeit.display.viewer
from pypeit.display.viewer import get_viewer, viewer_exists, wait_for_user
from pypeit.display import remote

#: Prefix for the tags of all canvas objects added by PypeIt
TAG_PREFIX = 'pypeit'

_recorder = None


class RecordedChannel:
    """
    Stand-in for a ginga channel in a process without a PypeIt viewer.

    Parameters
    ----------
    name : :obj:`str`
        Channel name.
    """
    def __init__(self, name):
        self.name = name


class RecordingViewer:
    """
    Stand-in for the PypeIt viewer in a process without one.

    The display functions record their calls instead of drawing; see
    :func:`show`.  Use :func:`get_recording_viewer` to get the instance of
    this process.
    """
    def __init__(self):
        #: The recorded calls, as ``(function name, channel name, keyword
        #: arguments)`` tuples
        self.ops = []

    @property
    def pending(self):
        """True if there are recorded displays not yet sent to the viewer."""
        return len(self.ops) > 0

    def record(self, func, ch=None, **kwargs):
        """
        Record a call of a display function.

        Parameters
        ----------
        func : :obj:`str`
            Name of the function in this module.
        ch : :class:`RecordedChannel`, optional
            The channel passed to the function, if any.
        **kwargs
            The other arguments of the function.
        """
        self.ops.append((func, None if ch is None else ch.name, kwargs))


def get_recording_viewer():
    """
    Return the :class:`RecordingViewer` of this process, creating it if
    necessary.

    Returns
    -------
    :class:`RecordingViewer`
        The recording viewer.
    """
    global _recorder
    if _recorder is None:
        _recorder = RecordingViewer()
        atexit.register(_send_at_exit)
    return _recorder


def _default_viewer():
    """
    Return the viewer used when none is provided: the PypeIt viewer of this
    process, if there is one, or the :class:`RecordingViewer`.
    """
    return get_viewer() if viewer_exists() else get_recording_viewer()


def _encode(value, directory, arrays):
    """
    Encode an argument of a recorded call for :func:`write_recorded`.

    Arrays are saved to ``.npy`` files in ``directory``; everything else must
    be JSON serializable.
    """
    if isinstance(value, np.ndarray):
        if value.dtype == object:
            return [_encode(v, directory, arrays) for v in value.tolist()]
        name = f'array{len(arrays):04d}.npy'
        np.save(Path(directory) / name, np.ascontiguousarray(value), allow_pickle=False)
        arrays.append(name)
        return {'__npy__': name}
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (list, tuple)):
        return [_encode(v, directory, arrays) for v in value]
    if isinstance(value, dict):
        return {'__dict__': {str(k): _encode(v, directory, arrays) for k, v in value.items()}}
    return value


def _decode(value, directory):
    """Decode an argument encoded by :func:`_encode`."""
    if isinstance(value, list):
        return [_decode(v, directory) for v in value]
    if isinstance(value, dict):
        if '__npy__' in value:
            return np.load(Path(directory) / value['__npy__'], allow_pickle=False)
        if '__dict__' in value:
            return {k: _decode(v, directory) for k, v in value['__dict__'].items()}
    return value


def write_recorded(ops, directory):
    """
    Write recorded display calls to a directory, to be read by
    :func:`replay_recorded`.

    Parameters
    ----------
    ops : :obj:`list`
        The calls recorded by a :class:`RecordingViewer`.
    directory : :obj:`str`, `Path`_
        Directory for the files; must exist.

    Returns
    -------
    `Path`_
        The file listing the calls (``display.json``); the arrays are saved
        in ``.npy`` files next to it.
    """
    arrays = []
    calls = [dict(func=func, chname=chname,
                  kwargs={k: _encode(v, directory, arrays) for k, v in kwargs.items()})
             for func, chname, kwargs in ops]
    manifest = Path(directory) / 'display.json'
    with open(manifest, 'w') as f:
        json.dump(calls, f)
    return manifest


def replay_recorded(viewer, manifest):
    """
    Display the calls recorded in another process.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.GingaShellViewer`
        The viewer to draw in.
    manifest : :obj:`str`, `Path`_
        The file written by :func:`write_recorded`.

    Returns
    -------
    :obj:`list`
        The names of the channels shown.
    """
    directory = Path(manifest).parent
    with open(manifest) as f:
        calls = json.load(f)
    chnames = []
    for call in calls:
        func = call['func']
        kwargs = {k: _decode(v, directory) for k, v in call['kwargs'].items()}
        if func == 'show_image':
            mask_rgba = kwargs.pop('mask_rgba', None)
            _, ch = show_image(viewer=viewer, **kwargs)
            if mask_rgba is not None:
                show_mask_rgba(viewer, ch, mask_rgba)
            if kwargs['chname'] not in chnames:
                chnames.append(kwargs['chname'])
            continue
        if func == 'clear_all':
            viewer.clear_all()
            chnames = []
            continue
        if func == 'clear_canvas':
            if kwargs['cname'] in viewer.channel_names():
                _clear_channel(viewer.channel(kwargs['cname']))
            continue
        if func == 'show_tilts':
            # Restore the table-like access, tilt_traces[key][0]
            kwargs['tilt_traces'] = {k: [v] for k, v in kwargs['tilt_traces'].items()}
        if not viewer.shell.has_channel(call['chname']):
            log.warning(f'Cannot draw {func}: channel {call["chname"]} does not exist.')
            continue
        globals()[func](viewer, viewer.channel(call['chname']), **kwargs)
    return [chname for chname in chnames if viewer.shell.has_channel(chname)]


def _send_recorded(message=None, block=True):
    """
    Send the recorded displays to the PypeIt viewer and, if ``block`` is
    True, wait for the user to press **Continue**.

    The arrays are sent through temporary files, which are only written if
    there is a viewer, and are deleted as soon as the viewer has read them.

    Problems reaching the viewer are logged as warnings; they never stop the
    calling code.
    """
    if _recorder is None or not _recorder.pending:
        return
    ops, _recorder.ops = _recorder.ops, []
    if 'PYTEST_CURRENT_TEST' in os.environ:
        log.info('Not sending displays to the PypeIt viewer while running tests.')
        return
    start = wait_for_user()
    try:
        # Make sure there is a viewer before writing any files.
        # NOTE: A new viewer is only started if someone can use it
        port = remote.connect(start=start)
        with tempfile.TemporaryDirectory(prefix='pypeit_display_') as tmpdir:
            manifest = write_recorded(ops, tmpdir)
            # The viewer has read the files once it waits for the user, so
            # delete them then, instead of when the user presses Continue
            remote.send_command(
                'debug', dict(manifest=str(manifest), message=message, wait=block and start),
                replace=False, timeout=None, port=port, start=start,
                on_waiting=lambda: shutil.rmtree(tmpdir, ignore_errors=True)
            )
    except PypeItError as e:
        log.warning(f'Could not show the display in the PypeIt viewer: {e}')


def _send_at_exit():
    """At exit, send any recorded displays that were never shown."""
    # NOTE: sys.last_value is set if the program is ending because of an
    # uncaught exception; never wait for the user in that case.
    if _recorder is not None and _recorder.pending and not hasattr(sys, 'last_value'):
        _send_recorded(message='press Continue to exit')


def show(block=True, message=None):
    """
    Show what has been displayed and, by default, wait for the user to press
    **Continue** in the PypeIt viewer.

    In a process without a PypeIt viewer, this sends the recorded displays
    to the viewer (see :class:`RecordingViewer`).

    Parameters
    ----------
    block : :obj:`bool`, optional
        Wait for the user.  If False, the displays are shown with the next
        call that waits (or when the program ends).
    message : :obj:`str`, optional
        What the user is asked to check, shown in the window title while
        waiting.
    """
    if viewer_exists():
        pypeit.display.viewer.show(block=block, message=message)
        return
    if block:
        _send_recorded(message=message)


def connect_to_ginga(host=None, port=None, raise_err=False, allow_new=False,
                     disable_plugins=None):
    """
    Return the PypeIt ginga viewer.

    .. deprecated::
        This function is kept for backwards compatibility; all arguments are
        ignored.  Use the ``show_*`` functions directly.

    Returns
    -------
    :class:`~pypeit.display.viewer.PypeItViewer`, :class:`RecordingViewer`
        The PypeIt viewer of this process, or the recording stand-in if this
        process has none.
    """
    return _default_viewer()


def _canvas(ch):
    """Return the canvas of a channel's main viewer."""
    return ch.fitsimage.get_canvas()


def _add(viewer, ch, obj, tagpfx=TAG_PREFIX):
    """Add a canvas object to a channel, tagged as a PypeIt object."""
    _canvas(ch).add(obj, tagpfx=tagpfx, redraw=False)
    # NOTE: Unlike a redraw of the canvas, this redraw is held while the
    # viewer's redraws are suppressed (see ``suppress_redraw``).
    ch.fitsimage.redraw(whence=3)
    viewer.pending = True


def _clear_channel(ch, tagpfx=TAG_PREFIX):
    """Delete the PypeIt objects with a given tag prefix from a channel canvas."""
    canvas = _canvas(ch)
    tags = canvas.get_tags_by_tag_pfx(tagpfx)
    if len(tags) > 0:
        canvas.delete_objects_by_tag(tags, redraw=True)


def show_image(inp, chname='Image', waveimg=None, rms_img=None, mask=None, exten=0, cuts=None,
               clear=False, wcs_match=False, viewer=None):
    """
    Display an image using Ginga.

    .. todo::
        - implement instrument specific reading
        - use the `mask` as a boolean mask if `bitmask` is not provided.

    Args:
        inp (:obj:`str`, numpy.ndarray):
            The image to view.  If a string is provided, it must be the
            name of a fits image that can be read by `astropy.io.fits`.
        chname (:obj:`str`, optional):
            The name of the ginga channel to use.
        waveimg (:obj:`numpy.ndarray`, optional):
            Wavelength image.
        rms_img (:obj:`numpy.ndarray`, optional):
            Per-pixel image of the wavelength-fit RMS, with the same shape as
            *waveimg*.  Each slit has a single RMS, so every pixel within a
            given slit holds the same value.  When provided the DEC readout
            in the ginga info bar is overloaded to show the wavelength-solution
            RMS of the slit under the cursor.  Pixels outside all slits should
            be zero or ``nan``; those values are suppressed in the display.
            Ignored when *waveimg* is ``None``.
        mask (:class:`~pypeit.images.ImageBitMaskArray`, optional):
            A bitmask array that designates a pixel as being masked.  Currently
            this is only used when displaying the spectral extraction result.
        exten (:obj:`int`, optional):
            The extension of the fits file with the image to show.  This
            is only used if the input is a file name.
        cuts (array-like, optional):
            Initial cut levels to apply when displaying the image.  This
            object must have a length of 2 with the lower and upper
            levels, respectively.
        clear (:obj:`bool`, optional):
            Clear any existing ginga viewer and its channels.
        wcs_match(:obj:`bool`, optional):
            Use this as a reference image for the WCS and match all
            image in other channels to it.
        viewer (:class:`~pypeit.display.viewer.GingaShellViewer`, optional):
            Viewer to use.  If None, use the PypeIt viewer of this process, if
            there is one; otherwise, the display is recorded and sent to the
            PypeIt viewer by :func:`show`.

    Returns:
        :obj:`tuple`: The viewer (:class:`~pypeit.display.viewer.PypeItViewer`)
        and the ginga channel (``ginga.rv.Channel.Channel``) with the displayed
        image, or their stand-ins (:class:`RecordingViewer` and
        :class:`RecordedChannel`), to pass to the other display functions.

    Raises:
        ValueError:
            Raised if `cuts` is provided and does not have two elements.
    """
    # Input checks
    if cuts is not None and len(cuts) != 2:
        raise ValueError('Input cuts must only have two elements, the lower and upper cut.')

    if viewer is None:
        viewer = _default_viewer()
    # Read or set the image data.  This will fail if the input is a
    # string and astropy.io.fits cannot read the image.
    img = io.fits_open(inp)[exten].data if isinstance(inp, (str, Path)) else inp
    img = np.asarray(img)
    if img.dtype == bool:
        img = img.astype(np.uint8)

    if isinstance(viewer, RecordingViewer):
        viewer.record('show_image', inp=img, chname=chname, waveimg=waveimg, rms_img=rms_img,
                      cuts=None if cuts is None else [float(c) for c in cuts], clear=clear,
                      wcs_match=wcs_match,
                      mask_rgba=None if mask is None else mask_flags_rgba(mask))
        return viewer, RecordedChannel(chname)

    if clear:
        viewer.clear_all()

    # NOTE: SlitImage requires the ginga widget toolkit to be chosen, which
    # is done when the viewer is created.
    from pypeit.display.slitwavelength import SlitImage
    ch = viewer.channel(chname)
    image = SlitImage(wav_np=waveimg, rms_np=rms_img, logger=viewer.shell.logger)
    image.load_data(img)
    image.set(name=chname, path=None)
    # These commands set up the viewer. They can be found at
    # ginga/ginga/ImageView.py
    fi = ch.fitsimage
    with fi.suppress_redraw:
        viewer.shell.add_image(chname, image, chname=chname)
        _clear_channel(ch)
        fi.set_color_map('ramp')
        fi.set_intensity_map('ramp')
        fi.set_color_algorithm('linear')
        fi.restore_contrast()
        fi.restore_cmap()
        if cuts is not None:
            fi.cut_levels(float(cuts[0]), float(cuts[1]))

    # WCS Match this to other images with this as the reference image?
    if wcs_match:
        viewer.set_wcs_match(chname)

    # If bitmask was passed in, assume this is an extraction qa image
    # and use the mask to identify why each pixel was masked
    if mask is not None:
        show_mask_flags(viewer, ch, mask)

    viewer.pending = True
    return viewer, ch


def mask_flags_rgba(mask):
    """
    Construct the image that colors the pixels flagged by an image bitmask by
    the reason they are flagged.

    Pixels flagged as bad pixels are magenta, cosmic rays are cyan, pixels
    masked during extraction are red, and pixels masked for any other reason
    are yellow.  Pixels off all slits, or not flagged, are transparent.

    Args:
        mask (:class:`~pypeit.images.ImageBitMaskArray`):
            Bitmask array with the reasons pixels are masked.

    Returns:
        `numpy.ndarray`_: RGBA image, with shape ``mask.shape + (4,)`` and
        type ``uint8``.
    """
    # Select pixels on any slit
    onslit = mask.flagged('OFFSLITS', invert=True)
    other_flags = list(mask.bit_keys())
    for flag in ['OFFSLITS', 'BPM', 'CR', 'EXTRACT']:
        other_flags.remove(flag)

    # Later flags take precedence where pixels have more than one flag
    rgba = np.zeros(onslit.shape + (4,), dtype=np.uint8)
    layers = [(mask.flagged(flag=other_flags), (255, 255, 0)),
              (mask.extract, (255, 0, 0)),
              (mask.cr, (0, 255, 255)),
              (mask.bpm, (255, 0, 255))]
    for flagged, rgb in layers:
        rgba[flagged & onslit] = rgb + (255,)
    return rgba


def show_mask_rgba(viewer, ch, rgba):
    """
    Overlay the image constructed by :func:`mask_flags_rgba`, with a legend.

    Args:
        viewer (:class:`~pypeit.display.viewer.PypeItViewer`):
            PypeIt ginga viewer
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        rgba (`numpy.ndarray`_):
            The RGBA image.
    """
    from ginga.RGBImage import RGBImage
    dc = viewer.canvas_types()
    _add(viewer, ch, dc.Image(0, 0, RGBImage(data_np=rgba), flipy=False))

    # Legend
    legend = [('BPM', 'magenta'), ('CR', 'cyan'), ('EXTRACT', 'red'), ('OTHER', 'yellow')]
    labels = [dc.Text(10, 20 + 20*i, label, color=color, fontsize=14, coord='window',
                      bgcolor='black', bgalpha=0.6)
              for i, (label, color) in enumerate(legend)]
    _add(viewer, ch, dc.CompoundObject(*labels))


def show_mask_flags(viewer, ch, mask):
    """
    Overlay the pixels flagged by an image bitmask, colored by the reason;
    see :func:`mask_flags_rgba`.

    Args:
        viewer (:class:`~pypeit.display.viewer.PypeItViewer`):
            PypeIt ginga viewer
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        mask (:class:`~pypeit.images.ImageBitMaskArray`):
            Bitmask array with the reasons pixels are masked.
    """
    if isinstance(viewer, RecordingViewer):
        viewer.record('show_mask_rgba', ch, rgba=mask_flags_rgba(mask))
        return
    show_mask_rgba(viewer, ch, mask_flags_rgba(mask))


def show_points(viewer, ch, spec, spat, color='cyan', legend=None, legend_spec=None, legend_spat=None):
    """
    Plot points in a ginga viewer

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.PypeItViewer`
        PypeIt ginga viewer
    ch : ``ginga.rv.Channel.Channel``
        Ginga channel
    spec : list
        List of spectral positions on image to plot
    spat : list
        List of spatial positions on image to plot
    color : str
        Color for points
    legend : str
        Label for a legend
    legend_spec : float
        Spectral pixel location for legend
    legend_spat : float
        Pixel location for legend

    """
    if isinstance(viewer, RecordingViewer):
        viewer.record('show_points', ch, spec=np.asarray(spec), spat=np.asarray(spat),
                      color=color, legend=legend, legend_spec=legend_spec,
                      legend_spat=legend_spat)
        return
    dc = viewer.canvas_types()
    objs = [dc.Point(float(_spat), float(_spec), 2, style='plus', color=color)
            for _spat, _spec in zip(spat, spec)]
    if legend is not None:
        spec_label = np.mean(np.array(spec)) if legend_spec is None else legend_spec
        spat_label = (np.mean(np.array(spat)) + 30) if legend_spat is None else legend_spat
        objs += [dc.Text(float(spat_label), float(spec_label), legend, color=color, fontsize=20)]
    _add(viewer, ch, dc.CompoundObject(*objs))


def show_text(viewer, ch, spat, spec, text, color='cyan', fontsize=20):
    """
    Write text on an image in a ginga viewer.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.PypeItViewer`
        PypeIt ginga viewer
    ch : ``ginga.rv.Channel.Channel``
        Ginga channel
    spat, spec : :obj:`float`
        Spatial (horizontal) and spectral (vertical) image coordinates of the
        start of the text.
    text : :obj:`str`
        Text to write.
    color : :obj:`str`, optional
        Text color.
    fontsize : :obj:`float`, optional
        Font size.
    """
    if isinstance(viewer, RecordingViewer):
        viewer.record('show_text', ch, spat=float(spat), spec=float(spec), text=text,
                      color=color, fontsize=fontsize)
        return
    dc = viewer.canvas_types()
    _add(viewer, ch, dc.Text(float(spat), float(spec), text, color=color, fontsize=fontsize))


# TODO: Should we continue to allow rotate as an option?
def show_slits(viewer, ch, left, right, slit_ids=None, left_ids=None, right_ids=None, maskdef_ids=None, spec_vals=None,
               rotate=False, pstep=50, clear=False, synced=True, tagpfx=TAG_PREFIX):
    r"""
    Overplot slits on the image in Ginga in the given channel

    Args:
        viewer (:class:`~pypeit.display.viewer.PypeItViewer`):
            PypeIt ginga viewer
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        left (`numpy.ndarray`_):
            Array with spatial position of left slit edges. Shape must be :math:`(N_{\rm
            spec},)` or :math:`(N_{\rm spec}, N_{\rm l-edge})`, and
            can be different from ``right`` unless ``synced`` is
            True.
        right (`numpy.ndarray`_):
            Array with spatial position of right slit edges. Shape must be :math:`(N_{\rm
            spec},)` or :math:`(N_{\rm spec}, N_{\rm r-edge})`, and
            can be different from ``left`` unless ``synced`` is True.
        spec_vals (`numpy.ndarray`_, optional):
            Array with spectral position of left and right slit edges. Shape must be :math:`(N_{\rm
            spec},)` or :math:`(N_{\rm spec}, N_{\rm r-edge})`. Currently it is only possible to input
            a single set of spec_vals for both ``left`` and ``right`` edges, but not possible to pass distinct
            spec_vals for left and right. If not passed in the default of np.arange(:math:`(N_{\rm spec},)`) will be used.
        slit_ids (:obj:`int`, array-like, optional):
            PypeIt ID numbers for the slits. If None, IDs run from -1 to
            :math:`-N_{\rm slits}`. If not None, shape must be
            :math:`(N_{\rm slits},)`. These are only used if
            ``synced`` is True.
        left_ids (:obj:`int`, array-like, optional):
            ID numbers for the left edges. If None, IDs run from -1
            to :math:`-N_{\rm l-edge}`. If not None, shape must be
            :math:`(N_{\rm l-edge},)`. These are only used if
            ``synced`` is False.
        right_ids (:obj:`int`, array-like, optional):
            ID numbers for the right edges. If None, IDs run from -1
            to :math:`-N_{\rm r-edge}`. If not None, shape must be
            :math:`(N_{\rm r-edge},)`. These are only used if
            ``synced`` is False.
        maskdef_ids (:obj:`int`, array-like, optional):
            slitmask IDs assigned to each slits. If None, IDs will not
            be shown. If not None, shape must be
            :math:`(N_{\rm slits},)`. These are only used if
            ``synced`` is True.
        rotate (:obj:`bool`, optional):
            Rotate the image?
        pstep (:obj:`int`, optional):
            Minimum step between the edge points that are drawn.  At most
            100 points are drawn for the part of each edge in view.
        clear (:obj:`bool`, optional):
            Clear the canvas?
        synced (:obj:`bool`, optional):
            Flag the left and right traces are synced into slits.
            Otherwise, the edges are treated separately. If True, the
            number of left and right edges must be the same and
            ``left_ids`` and ``right_ids`` are ignored.
        tagpfx (:obj:`str`, optional):
            Prefix for the tags of the canvas objects; see
            :func:`clear_overlays`.  Must start with ``'pypeit'``.
    """
    if isinstance(viewer, RecordingViewer):
        viewer.record('show_slits', ch, left=left, right=right, slit_ids=slit_ids,
                      left_ids=left_ids, right_ids=right_ids, maskdef_ids=maskdef_ids,
                      spec_vals=spec_vals, rotate=rotate, pstep=pstep, clear=clear,
                      synced=synced, tagpfx=tagpfx)
        return
    # Only redraw the channel once all the overlays have been added
    with ch.fitsimage.suppress_redraw:
        _show_slits(viewer, ch, left, right, slit_ids=slit_ids, left_ids=left_ids,
                    right_ids=right_ids, maskdef_ids=maskdef_ids, spec_vals=spec_vals,
                    rotate=rotate, pstep=pstep, clear=clear, synced=synced, tagpfx=tagpfx)


def _show_slits(viewer, ch, left, right, slit_ids=None, left_ids=None, right_ids=None,
                maskdef_ids=None, spec_vals=None, rotate=False, pstep=50, clear=False,
                synced=True, tagpfx=TAG_PREFIX):
    """Add the slit overlays to a channel; see :func:`show_slits`."""
    from pypeit.display.overlays import TraceOverlay

    # Setup the trace data and IDs
    _left = left.reshape(-1,1) if left.ndim == 1 else left
    nleft = _left.shape[1]

    _right = right.reshape(-1,1) if right.ndim == 1 else right
    nright = _right.shape[1]

    nspec = _left.shape[0]
    if _right.shape[0] != nspec:
        # TODO: Any reason to remove this restriction?
        raise PypeItError('Input left and right edges have different spectral lengths.')

    # Spectral pixel location
    if spec_vals is not None:
        y = spec_vals.reshape(-1,1) if spec_vals.ndim == 1 else spec_vals
    else:
        y = np.arange(nspec, dtype=float)[:, np.newaxis]

    # Check input
    if synced:
        if left.shape != right.shape:
            raise PypeItError('Input left and right traces must have the same shape if they have been '
                       'synchronized into slits.')
        if left_ids is not None or right_ids is not None:
            log.warning('For showing synced edges, left and right ID numbers are ignored.')
        nslits = _left.shape[1]
        _slit_ids = np.arange(nslits) if slit_ids is None else np.atleast_1d(slit_ids)
        if len(_slit_ids) != nslits:
            raise PypeItError('Incorrect number of slit IDs provided.')
        _maskdef_ids = np.atleast_1d(maskdef_ids) \
                            if maskdef_ids is not None and np.asarray(maskdef_ids).size == nslits \
                                else None
    else:
        _left_ids = -np.arange(nleft) if left_ids is None else np.atleast_1d(left_ids)
        if len(_left_ids) != nleft:
            raise PypeItError('Incorrect number of left IDs provided.')
        _right_ids = -np.arange(nright) if right_ids is None else np.atleast_1d(right_ids)
        if len(_right_ids) != nright:
            raise PypeItError('Incorrect number of right IDs provided.')

    if clear:
        _clear_channel(ch)

    def _overlay(x, **kwargs):
        # Swap the image axes if requested
        _x, _y = np.broadcast_arrays(x, y)
        if rotate:
            _x, _y = _y, _x
        return TraceOverlay(_x, y=_y, min_stride=pstep, rot_deg=0. if rotate else 90.,
                            what='slit edges', owner=ch.fitsimage, **kwargs)

    # Edges
    _add(viewer, ch, tagpfx=tagpfx, obj=_overlay(_left, colors='green', fontsize=20.,
                              labels=None if synced else [f'S{i}' for i in _left_ids],
                              label_colors='aquamarine', label_offset=(12., 0.)))
    _add(viewer, ch, tagpfx=tagpfx, obj=_overlay(_right, colors='magenta', fontsize=20.,
                              labels=None if synced else [f'S{i}' for i in _right_ids],
                              label_offset=(-12., 0.)))

    # Plot slit labels, if synced
    if synced:
        _slit_id_loc = _left + 0.45*(_right - _left)
        # NOTE: The labels are rotated by 90 deg, so they extend upward from
        # their anchor.  The slit and slitmask IDs are placed below the center
        # of the visible part of the slit, where they do not overlap the
        # object names drawn by show_trace.
        _add(viewer, ch, tagpfx=tagpfx, obj=_overlay(_slit_id_loc, draw_lines=False, fontsize=20.,
                                  labels=[f'S{i}' for i in _slit_ids], label_colors='aquamarine',
                                  label_offset=(0., -100.)))
        if _maskdef_ids is not None:
            _add(viewer, ch, tagpfx=tagpfx, obj=_overlay(_slit_id_loc, draw_lines=False, fontsize=20.,
                                      labels=[f'{i}' for i in _maskdef_ids], label_colors='cyan',
                                      label_offset=(0., -220.)))


def show_trace(viewer, ch, trace, trc_name=None, maskdef_extr=None, manual_extr=None, clear=False,
               rotate=False, pstep=3, yval=None, color='blue', tagpfx=TAG_PREFIX):
    r"""
    Overplot object traces on the image in Ginga in the given channel.

    For more than 200 traces (e.g., fiber-fed IFUs), the traces are only drawn
    when the view is zoomed in enough to distinguish adjacent traces.

    Args:
        viewer (:class:`~pypeit.display.viewer.PypeItViewer`):
            PypeIt ginga viewer.
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel.
        trace (`numpy.ndarray`_):
            Array with spatial position of the object traces on the detector.
            Shape must be :math:`(N_{\rm spec},)` or :math:`(N_{\rm spec}, N_{\rm trace})`.
        trc_name (`numpy.ndarray`_, optional):
            Array with Trace names. Shape must be :math:`(N_{\rm trace},)`.
        maskdef_extr (`numpy.ndarray`_, optional):
            Array with the maskdef extraction flags. Shape must be :math:`(N_{\rm trace},)`.
        manual_extr (`numpy.ndarray`_, optional):
            Array with the manual extraction flags. Shape must be :math:`(N_{\rm trace},)`.
        clear (:obj:`bool`, optional):
            Clear the canvas?
        rotate (:obj:`bool`, optional):
            Rotate the image?
        pstep (:obj:`int`, optional):
            Minimum step between the trace points that are drawn.  At most
            100 points are drawn for the part of each trace in view.
        yval (`numpy.ndarray`_, optional):
            Array with spectral position of the object traces. Shape must be :math:`(N_{\rm spec},)`
            or :math:`(N_{\rm spec}, N_{\rm trace})`. If not passed in, the default of
            np.arange(:math:`(N_{\rm spec},)`) will be used.
        color (str, optional):
            If None, the traces are not drawn (only their names).  Otherwise,
            traces are orange, or yellow (maskdef extractions) or light blue
            (manual extractions).
        tagpfx (:obj:`str`, optional):
            Prefix for the tags of the canvas objects; see
            :func:`clear_overlays`.  Must start with ``'pypeit'``.

    """
    if isinstance(viewer, RecordingViewer):
        viewer.record('show_trace', ch, trace=np.asarray(trace),
                      trc_name=None if trc_name is None else np.asarray(trc_name),
                      maskdef_extr=None if maskdef_extr is None else np.asarray(maskdef_extr),
                      manual_extr=None if manual_extr is None else np.asarray(manual_extr),
                      clear=clear, rotate=rotate, pstep=pstep, yval=yval, color=color,
                      tagpfx=tagpfx)
        return

    from pypeit.display.overlays import TraceOverlay

    if clear:
        _clear_channel(ch)

    if trace.ndim == 1:
        trace = trace.reshape(-1,1)

    ntrace = trace.shape[1]
    _maskdef_extr = ntrace*[False] if maskdef_extr is None else maskdef_extr
    _manual_extr = ntrace*[False] if manual_extr is None else manual_extr
    _trc_name = ntrace*[''] if trc_name is None else trc_name

    # Show
    if yval is None:
        y = np.arange(trace.shape[0], dtype=float)[:, None]
    else:
        y = yval.reshape(-1, 1) if yval.ndim == 1 else yval
    x, y = np.broadcast_arrays(trace, y)
    if rotate:
        x, y = y, x

    colors = []
    for i in range(ntrace):
        if _maskdef_extr[i]:
            _color = '#f0e442' if color is not None else color
        elif _manual_extr[i]:
            _color = '#33ccff' if color is not None else color
        else:
            _color = 'orange' if color is not None else color
        colors.append(_color)
    label_colors = [c if c is not None else 'orange' for c in colors]

    overlay = TraceOverlay(x, y=y, colors=colors, labels=_trc_name, label_colors=label_colors,
                           fontsize=17., rot_deg=0. if rotate else 90., min_stride=pstep,
                           what='object traces', note_index=1, owner=ch.fitsimage)
    _add(viewer, ch, overlay, tagpfx=tagpfx)
    if not rotate:
        overlay.enable_hover(ch.fitsimage)


def clear_overlays(ch, tagpfx):
    """
    Remove overlays added with a given tag prefix (e.g., by
    :func:`show_slits` or :func:`show_trace`) from a channel.

    Args:
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        tagpfx (:obj:`str`):
            Tag prefix of the overlays to remove.
    """
    if isinstance(ch, RecordedChannel):
        get_recording_viewer().record('clear_overlays', ch, tagpfx=tagpfx)
        return
    _clear_channel(ch, tagpfx=tagpfx)


def clear_canvas(cname):
    """
    Clear the ginga canvas

    Args:
        cname (str):  Channel name

    """
    viewer = _default_viewer()
    if isinstance(viewer, RecordingViewer):
        viewer.record('clear_canvas', cname=cname)
        return
    if cname in viewer.channel_names():
        _clear_channel(viewer.channel(cname))


def clear_all(allow_new=False):
    """
    Clear all of the ginga canvasses.

    Args:
        allow_new (:obj:`bool`, optional):
            Ignored; kept for backwards compatibility.
    """
    viewer = _default_viewer()
    if isinstance(viewer, RecordingViewer):
        viewer.record('clear_all')
        return
    viewer.clear_all()


def show_tilts(
    viewer, ch, tilt_traces, yoff=0., xoff=0., points=True, nspec=None, pstep=3,
    clear_canvas=False, tagpfx=TAG_PREFIX
):
    """
    Show the arc tilts on the input channel

    Args:
        viewer (:class:`~pypeit.display.viewer.PypeItViewer`):
            PypeIt ginga viewer
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        tilt_traces (`astropy.table.Table`_):
            Table containing the traced and fitted tilts
        yoff (float, optional):
            Offset tilts by this amount
        xoff (float, optional):
            Offset tilts by this amount
        points (bool, optional):
            Plot the Gaussian-weighted tilt centers
        nspec (int, optional):
            Number of spectral pixels in the TiltImage
        pstep (int, optional):
            Show every pstep point of the tilts as opposed to *every*
            point, recommended for speed.
        clear_canvas (bool, optional):
            Clear the canvas first?
        tagpfx (:obj:`str`, optional):
            Prefix for the tags of the canvas objects; see
            :func:`clear_overlays`.  Must start with ``'pypeit'``.

    """
    if tilt_traces is None:
        raise PypeItError('No tilts have been traced or fitted')

    if isinstance(viewer, RecordingViewer):
        # Only the first row of the table is used
        viewer.record('show_tilts', ch,
                      tilt_traces={k: np.asarray(tilt_traces[k][0]) for k in tilt_traces.keys()},
                      yoff=yoff, xoff=xoff, points=points, pstep=pstep,
                      clear_canvas=clear_canvas, tagpfx=tagpfx)
        return

    # Only redraw the channel once all the overlays have been added
    with ch.fitsimage.suppress_redraw:
        _show_tilts(viewer, ch, tilt_traces, yoff=yoff, xoff=xoff, points=points, pstep=pstep,
                    clear_canvas=clear_canvas, tagpfx=tagpfx)


def _show_tilts(viewer, ch, tilt_traces, yoff=0., xoff=0., points=True, pstep=3,
                clear_canvas=False, tagpfx=TAG_PREFIX):
    """Add the tilt overlays to a channel; see :func:`show_tilts`."""
    from pypeit.display.overlays import MarkerOverlay, PolylineOverlay

    if clear_canvas:
        _clear_channel(ch)

    dc = viewer.canvas_types()

    # Plot traced tilts
    if 'goodpix_tilt' in tilt_traces.keys() and tilt_traces['goodpix_tilt'][0].size > 0 and points:
        _add(viewer, ch, MarkerOverlay(tilt_traces['goodpix_spat'][0] + xoff,
                                       tilt_traces['goodpix_tilt'][0] + yoff, color='cyan', owner=ch.fitsimage),
             tagpfx=tagpfx)

    # Plot the 2D fitted tilts
    # loop over each line, this allows to use type='path' and therefore a faster plotting
    if 'good2dfit_lid' in tilt_traces.keys():
        lid = tilt_traces['good2dfit_lid'][0]
        spat = tilt_traces['good2dfit_spat'][0] + xoff
        tilt = tilt_traces['good2dfit_tilt'][0] + yoff
        # Group the points by line (keeping their order within each line)
        srt = np.argsort(lid, kind='stable')
        _, start = np.unique(lid[srt], return_index=True)
        lines = [(x[::pstep], y[::pstep])
                 for x, y in zip(np.split(spat[srt], start[1:]), np.split(tilt[srt], start[1:]))]
        if len(lines) > 0:
            _add(viewer, ch, PolylineOverlay(lines, color='blue', linewidth=1,
                                             owner=ch.fitsimage),
                 tagpfx=tagpfx)

    # Now plot the masked traces and the rejected 2D fits
    # masked traces
    if 'badpix_tilt' in tilt_traces.keys() and tilt_traces['badpix_tilt'][0].size > 0:
        _add(viewer, ch, MarkerOverlay(tilt_traces['badpix_spat'][0] + xoff,
                                       tilt_traces['badpix_tilt'][0] + yoff, color='red', owner=ch.fitsimage),
             tagpfx=tagpfx)
    # rejected fit
    if 'bad2dfit_tilt' in tilt_traces.keys() and tilt_traces['bad2dfit_tilt'][0].size > 0:
        _add(viewer, ch, MarkerOverlay(tilt_traces['bad2dfit_spat'][0] + xoff,
                                       tilt_traces['bad2dfit_tilt'][0] + yoff, color='yellow', owner=ch.fitsimage),
             tagpfx=tagpfx)

    # Add text
    text_str = ['Masked pixel', 'Rejected in fit', 'Good tilt fit']
    text_color = ['red', 'yellow', 'blue']
    if points:
        text_str += ['Good pixel']
        text_color += ['cyan']
    _add(viewer, ch, dc.CompoundObject(*[dc.Text(10, 20 + 20*i, s, color=c, fontsize=14,
                                                 coord='window', bgcolor='black', bgalpha=0.6)
                                         for i, (s, c) in enumerate(zip(text_str, text_color))]),
         tagpfx=tagpfx)


def show_scattered_light(image_list, slits=None, wcs_match=True):
    """
    Interface to ginga to show the quality of the Scattered Light subtraction

    Parameters
    ----------
    image_list : zip
        A zip of the images to show, their names, and the scales
    slits : :class:`~pypeit.slittrace.SlitTraceSet`, optional
        The current slit traces
    wcs_match : :obj:`bool`, optional
        Use a reference image for the WCS and match all image in other channels to it.
    """
    if slits is not None:
        left, right, mask = slits.select_edges()
        gpm = mask == 0
    # Loop me
    clear = True
    for img, name, cut in image_list:
        if img is None:
            continue
        viewer, ch = show_image(img, chname=name, cuts=cut, wcs_match=wcs_match, clear=clear)
        if slits is not None:
            show_slits(viewer, ch, left[:, gpm], right[:, gpm], slit_ids=slits.spat_id[gpm])
        # Turn off clear
        if clear:
            clear = False
    show()


def spec1d_channel_name(filename, channels):
    """
    Select the name of the channel used to show a 1D spectrum file.

    The name is the file name without its extension.  If a channel with this
    name already shows a different file (e.g., a file with the same name in
    another directory) or is not a 1D spectrum channel, a suffix is added
    (e.g., ``spec1d_file (2)``).

    Parameters
    ----------
    filename : :obj:`str`, `Path`_
        File to show.
    channels : :obj:`dict`
        The existing channels.  Keys are the channel names, and values are the
        files shown by their ``Spec1dView`` plugins (None if the channel does
        not show a 1D spectrum).

    Returns
    -------
    :obj:`str`
        Name of the channel.  If it is one of the existing channels, that
        channel already shows ``filename``.
    """
    stem = Path(filename).stem
    path = Path(filename).resolve()
    i = 1
    while True:
        chname = stem if i == 1 else f'{stem} ({i})'
        if chname not in channels:
            return chname
        if channels[chname] is not None and Path(channels[chname]).resolve() == path:
            return chname
        i += 1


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
    it in a viewer of its own (see :func:`~pypeit.display.viewer.run_window`).

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.GingaShellViewer`, optional
        Viewer to use.  If None, use the PypeIt viewer of this process (see
        :func:`~pypeit.display.viewer.get_viewer`).
    """
    if viewer is None:
        viewer = get_viewer()
    shell = viewer.shell

    chname, plname = "QuickLook", "QLView"
    channel = viewer.channel(chname)
    if not channel.opmon.is_active(plname):
        shell.start_local_plugin(chname, plname)
    shell.change_channel(chname)
