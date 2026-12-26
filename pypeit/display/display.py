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
:mod:`pypeit.display.viewer.debug`).

This module does not import ginga's GUI modules.  Everything is drawn by
:mod:`pypeit.display.viewer.draw`, in the process that runs the viewer.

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

from pypeit import log
from pypeit import PypeItError
from pypeit import io
from pypeit.display import remote

#: Prefix for the tags of all canvas objects added by PypeIt
TAG_PREFIX = 'pypeit'

# The viewer used by the functions of this module: the PypeIt viewer, if it
# runs in this process, or else a RecordingViewer
_viewer = None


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
    :func:`show`.  Use :func:`current_viewer` to get the instance of this
    process.
    """
    #: This viewer only records what it is asked to show
    recording = True

    #: This viewer is never shut down
    closed = False

    def __init__(self):
        #: The recorded calls, as ``(function name, channel name, keyword
        #: arguments)`` tuples
        self.ops = []

    @property
    def pending(self):
        """
        True if there are recorded displays not yet sent to the viewer.
        """
        return len(self.ops) > 0

    def draw(self, func, ch=None, **kwargs):
        """
        Record a call of one of the functions in
        :mod:`pypeit.display.viewer.draw`.

        Parameters
        ----------
        func : :obj:`str`
            Name of the function.
        ch : :class:`RecordedChannel`, optional
            The channel passed to the function, if any.
        **kwargs
            The other arguments of the function.

        Returns
        -------
        :class:`RecordedChannel`
            The channel, if ``func`` is ``'show_image'``, or None.
        """
        self.ops.append((func, None if ch is None else ch.name, kwargs))
        return None if func != 'show_image' else RecordedChannel(kwargs['chname'])


def set_viewer(viewer):
    """
    Set the viewer used by the functions of this module.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.app.PypeItViewer`
        The PypeIt viewer that runs in this process.
    """
    global _viewer
    _viewer = viewer


def viewer_exists():
    """
    Check if the PypeIt viewer runs in this process.

    Returns
    -------
    :obj:`bool`
        True if the viewer exists and has not been shut down.
    """
    return _viewer is not None and not _viewer.recording and not _viewer.closed


def current_viewer():
    """
    Return the viewer used when none is provided.

    Returns
    -------
    :class:`~pypeit.display.viewer.app.PypeItViewer`, :class:`RecordingViewer`
        The PypeIt viewer, if it runs in this process; otherwise, the
        :class:`RecordingViewer`, which is created if necessary.
    """
    if _viewer is None or _viewer.closed:
        set_viewer(RecordingViewer())
        atexit.register(_send_at_exit, _viewer)
    return _viewer


def wait_for_user(platform=None):
    """
    Check if displays should wait for the user to press **Continue**.

    Displays do not wait when nobody can press it:

        - when running under ``pytest``, or

        - when Qt runs without a display (the ``offscreen`` or ``minimal``
          Qt platforms; e.g., with ``QT_QPA_PLATFORM=offscreen``).

    Parameters
    ----------
    platform : :obj:`str`, optional
        Name of the Qt platform.  If None, use the ``QT_QPA_PLATFORM``
        environment variable.

    Returns
    -------
    :obj:`bool`
        True if displays should wait for the user.
    """
    if 'PYTEST_CURRENT_TEST' in os.environ:
        return False
    _platform = os.environ.get('QT_QPA_PLATFORM', '') if platform is None else platform
    return _platform.split(':')[0] not in ['offscreen', 'minimal']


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


def write_recorded(ops, directory):
    """
    Write recorded display calls to a directory, to be read by
    :func:`~pypeit.display.viewer.debug.replay_recorded`.

    Parameters
    ----------
    ops : :obj:`list`
        The calls recorded by a :class:`RecordingViewer`.
    directory : :obj:`str`, :class:`pathlib.Path`
        Directory for the files; must exist.

    Returns
    -------
    :class:`pathlib.Path`
        The file listing the calls (``display.json``); the arrays are saved
        in ``.npy`` files next to it.
    """
    arrays = []
    calls = [
        dict(
            func=func, chname=chname,
            kwargs={k: _encode(v, directory, arrays) for k, v in kwargs.items()}
        ) for func, chname, kwargs in ops
    ]
    manifest = Path(directory) / 'display.json'
    with open(manifest, 'w') as f:
        json.dump(calls, f)
    return manifest


def _send_recorded(recorder, message=None):
    """
    Send the recorded displays to the PypeIt viewer, and wait for the user to
    press **Continue**.

    The arrays are sent through temporary files, which are only written if
    there is a viewer, and are deleted as soon as the viewer has read them.

    Problems reaching the viewer are logged as warnings; they never stop the
    calling code.

    Parameters
    ----------
    recorder : :class:`RecordingViewer`
        The recorded displays, which are then removed from it.
    message : :obj:`str`, optional
        What the user is asked to check.
    """
    if not recorder.pending:
        return
    ops, recorder.ops = recorder.ops, []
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
                'debug', dict(manifest=str(manifest), message=message, wait=start),
                replace=False, timeout=None, port=port, start=start,
                on_waiting=lambda: shutil.rmtree(tmpdir, ignore_errors=True)
            )
    except PypeItError as e:
        log.warning(f'Could not show the display in the PypeIt viewer: {e}')


def _send_at_exit(recorder):
    """
    At exit, send any recorded displays that were never shown.

    Parameters
    ----------
    recorder : :class:`RecordingViewer`
        The recorded displays.
    """
    # NOTE: sys.last_value is set if the program is ending because of an
    # uncaught exception; never wait for the user in that case.
    if recorder.pending and not hasattr(sys, 'last_value'):
        _send_recorded(recorder, message='press Continue to exit')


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
        _viewer.show(block=block, message=message)
    elif block:
        _send_recorded(current_viewer(), message=message)


def connect_to_ginga(host=None, port=None, raise_err=False, allow_new=False, disable_plugins=None):
    """
    Return the PypeIt ginga viewer.

    .. deprecated::
        This function is kept for backwards compatibility; all arguments are
        ignored.  Use the ``show_*`` functions directly.

    Returns
    -------
    :class:`~pypeit.display.viewer.app.PypeItViewer`, :class:`RecordingViewer`
        The PypeIt viewer of this process, or the recording stand-in if this
        process has none.
    """
    return current_viewer()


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
        viewer (:class:`~pypeit.display.viewer.shell.GingaShellViewer`, optional):
            Viewer to use.  If None, use the PypeIt viewer of this process, if
            there is one; otherwise, the display is recorded and sent to the
            PypeIt viewer by :func:`show`.

    Returns:
        :obj:`tuple`: The viewer
        (:class:`~pypeit.display.viewer.app.PypeItViewer`) and the ginga
        channel (``ginga.rv.Channel.Channel``) with the displayed image, or
        their stand-ins (:class:`RecordingViewer` and
        :class:`RecordedChannel`), to pass to the other display functions.

    Raises:
        ValueError:
            Raised if `cuts` is provided and does not have two elements.
    """
    # Input checks
    if cuts is not None and len(cuts) != 2:
        raise ValueError('Input cuts must only have two elements, the lower and upper cut.')

    _viewer = current_viewer() if viewer is None else viewer
    # Read or set the image data.  This will fail if the input is a
    # string and astropy.io.fits cannot read the image.
    img = io.fits_open(inp)[exten].data if isinstance(inp, (str, Path)) else inp
    img = np.asarray(img)
    if img.dtype == bool:
        img = img.astype(np.uint8)
    # If a bitmask was passed in, assume this is an extraction QA image and use
    # the mask to identify why each pixel was masked
    ch = _viewer.draw(
        'show_image', inp=img, chname=chname, waveimg=waveimg, rms_img=rms_img,
        cuts=None if cuts is None else [float(c) for c in cuts], clear=clear, wcs_match=wcs_match,
        mask_rgba=None if mask is None else mask_flags_rgba(mask)
    )
    return _viewer, ch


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
        :class:`numpy.ndarray`: RGBA image, with shape ``mask.shape + (4,)``
        and type ``uint8``.
    """
    # Select pixels on any slit
    onslit = mask.flagged('OFFSLITS', invert=True)
    other_flags = list(mask.bit_keys())
    for flag in ['OFFSLITS', 'BPM', 'CR', 'EXTRACT']:
        other_flags.remove(flag)

    # Later flags take precedence where pixels have more than one flag
    rgba = np.zeros(onslit.shape + (4,), dtype=np.uint8)
    layers = [
        (mask.flagged(flag=other_flags), (255, 255, 0)), (mask.extract, (255, 0, 0)),
        (mask.cr, (0, 255, 255)), (mask.bpm, (255, 0, 255))
    ]
    for flagged, rgb in layers:
        rgba[flagged & onslit] = rgb + (255,)
    return rgba


def show_mask_flags(viewer, ch, mask):
    """
    Overlay the pixels flagged by an image bitmask, colored by the reason;
    see :func:`mask_flags_rgba`.

    Args:
        viewer (:class:`~pypeit.display.viewer.app.PypeItViewer`):
            PypeIt ginga viewer
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel
        mask (:class:`~pypeit.images.ImageBitMaskArray`):
            Bitmask array with the reasons pixels are masked.
    """
    viewer.draw('show_mask_rgba', ch, rgba=mask_flags_rgba(mask))


def show_points(viewer, ch, spec, spat, color='cyan', legend=None, legend_spec=None, legend_spat=None):
    """
    Plot points in a ginga viewer

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.app.PypeItViewer`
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
    viewer.draw(
        'show_points', ch, spec=np.asarray(spec), spat=np.asarray(spat), color=color,
        legend=legend, legend_spec=legend_spec, legend_spat=legend_spat
    )


def show_legend(viewer, ch, labels, colors, tagpfx=TAG_PREFIX):
    """
    Show a legend in the top-left corner of a channel.

    The legend stays in place when the image is panned or zoomed.  A second
    legend in the same channel would be drawn on top of the first one, so
    include all the labels in one call.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.app.PypeItViewer`
        PypeIt ginga viewer
    ch : ``ginga.rv.Channel.Channel``
        Ginga channel
    labels : :obj:`list`
        Labels, from top to bottom.
    colors : :obj:`list`
        Color of each label.
    tagpfx : :obj:`str`, optional
        Prefix for the tag of the legend; see :func:`clear_overlays`.  Must
        start with ``'pypeit'``.

    Raises
    ------
    ValueError
        Raised if the numbers of labels and colors are different.
    """
    if len(labels) != len(colors):
        raise ValueError('The legend must have one color for each label.')
    viewer.draw('show_legend', ch, labels=list(labels), colors=list(colors), tagpfx=tagpfx)


# TODO: Should we continue to allow rotate as an option?
def show_slits(viewer, ch, left, right, slit_ids=None, left_ids=None, right_ids=None, maskdef_ids=None, spec_vals=None,
               rotate=False, pstep=50, clear=False, synced=True, tagpfx=TAG_PREFIX):
    r"""
    Overplot slits on the image in Ginga in the given channel

    Args:
        viewer (:class:`~pypeit.display.viewer.app.PypeItViewer`):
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
    viewer.draw(
        'show_slits', ch, left=left, right=right, slit_ids=slit_ids, left_ids=left_ids,
        right_ids=right_ids, maskdef_ids=maskdef_ids, spec_vals=spec_vals, rotate=rotate,
        pstep=pstep, clear=clear, synced=synced, tagpfx=tagpfx
    )


def show_trace(viewer, ch, trace, trc_name=None, maskdef_extr=None, manual_extr=None, clear=False,
               rotate=False, pstep=3, yval=None, color='blue', tagpfx=TAG_PREFIX):
    r"""
    Overplot object traces on the image in Ginga in the given channel.

    For more than 200 traces (e.g., fiber-fed IFUs), the traces are only drawn
    when the view is zoomed in enough to distinguish adjacent traces.

    Args:
        viewer (:class:`~pypeit.display.viewer.app.PypeItViewer`):
            PypeIt ginga viewer.
        ch (``ginga.rv.Channel.Channel``):
            Ginga channel.
        trace (`numpy.ndarray`_):
            Array with spatial position of the object traces on the detector.
            Shape must be :math:`(N_{\rm spec},)` or :math:`(N_{\rm spec}, N_{\rm trace})`.
        trc_name (:obj:`str`, `numpy.ndarray`_, optional):
            Array with Trace names. Shape must be :math:`(N_{\rm trace},)`.
            Can be a string for a single trace.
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
    viewer.draw(
        'show_trace', ch, trace=np.asarray(trace),
        trc_name=None if trc_name is None else np.atleast_1d(trc_name),
        maskdef_extr=None if maskdef_extr is None else np.asarray(maskdef_extr),
        manual_extr=None if manual_extr is None else np.asarray(manual_extr), clear=clear,
        rotate=rotate, pstep=pstep, yval=yval, color=color, tagpfx=tagpfx
    )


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
    current_viewer().draw('clear_overlays', ch, tagpfx=tagpfx)


def clear_canvas(cname):
    """
    Clear the ginga canvas

    Args:
        cname (str):  Channel name

    """
    current_viewer().draw('clear_canvas', cname=cname)


def clear_all(allow_new=False):
    """
    Clear all of the ginga canvasses.

    Args:
        allow_new (:obj:`bool`, optional):
            Ignored; kept for backwards compatibility.
    """
    current_viewer().draw('clear_all')


def show_tilts(
    viewer, ch, tilt_traces, yoff=0., xoff=0., points=True, nspec=None, pstep=3,
    clear_canvas=False, tagpfx=TAG_PREFIX
):
    """
    Show the arc tilts on the input channel

    Args:
        viewer (:class:`~pypeit.display.viewer.app.PypeItViewer`):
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
    # Only the first row of the table is used
    viewer.draw(
        'show_tilts', ch,
        tilt_traces={k: np.asarray(tilt_traces[k][0]) for k in tilt_traces.keys()}, yoff=yoff,
        xoff=xoff, points=points, pstep=pstep, clear_canvas=clear_canvas, tagpfx=tagpfx
    )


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
