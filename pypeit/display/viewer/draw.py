"""
Functions that draw in the PypeIt viewer.

Each function draws what is requested with the function of the same name in
:mod:`pypeit.display.display`, which describes the arguments.  They are called
with :func:`pypeit.display.viewer.shell.GingaShellViewer.draw`, on ginga's GUI
thread.  The displays made by another process are first recorded by that
process, and then drawn with the same functions; see
:mod:`pypeit.display.viewer.debug`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import numpy as np

from ginga.canvas.CanvasObject import get_canvas_types
from ginga.RGBImage import RGBImage

from pypeit import log
from pypeit import PypeItError
from pypeit.display.display import TAG_PREFIX
from pypeit.display.viewer.overlays import MarkerOverlay, PolylineOverlay, TraceOverlay
from pypeit.display.viewer.slitimage import SlitImage

# A note from ejeschke on how to use the canvas add command in ginga:
# https://github.com/ejeschke/ginga/issues/720
# The add() command can add any of the shape types that are defined under
# ginga.canvas.types.  The good part is that if you go to that directory in the
# ginga source tree (ginga/canvas/types) and browse the source, you will find a
# parameter description table at the beginning of each type definition,
# describing each parameter in the type and what it is for.  Most of the
# standard geometric types are in basic.py and there are specialized ones in
# utils.py, astro.py and layer.py.  Looking at the classes will also tell you
# which parameters are positional and which are keyword.


def _canvas(ch):
    """
    Return the canvas of a channel's main viewer.
    """
    return ch.fitsimage.get_canvas()


def _add(viewer, ch, obj, tagpfx=TAG_PREFIX):
    """
    Add a canvas object to a channel, tagged as a PypeIt object.
    """
    _canvas(ch).add(obj, tagpfx=tagpfx, redraw=False)
    # NOTE: Unlike a redraw of the canvas, this redraw is held while the
    # viewer's redraws are suppressed (see ``suppress_redraw``).
    ch.fitsimage.redraw(whence=3)
    viewer.pending = True


def clear_overlays(viewer, ch, tagpfx=TAG_PREFIX):
    """
    Delete the PypeIt objects with a given tag prefix from a channel.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer.  Not used.
    ch : ``ginga.rv.Channel.Channel``
        The channel.
    tagpfx : :obj:`str`, optional
        Tag prefix of the objects to delete.
    """
    canvas = _canvas(ch)
    tags = canvas.get_tags_by_tag_pfx(tagpfx)
    if len(tags) > 0:
        canvas.delete_objects_by_tag(tags, redraw=True)


def clear_canvas(viewer, cname):
    """
    Clear the canvas of a channel, if it exists.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer.
    cname : :obj:`str`
        Channel name.
    """
    if cname in viewer.channel_names():
        clear_overlays(viewer, viewer.channel(cname))


def clear_all(viewer):
    """
    Delete all channels.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer.
    """
    viewer.clear_all()


def show_image(
    viewer, inp, chname='Image', waveimg=None, rms_img=None, cuts=None, clear=False,
    wcs_match=False, mask_rgba=None
):
    """
    Show an image in a channel; see
    :func:`pypeit.display.display.show_image`.

    Returns
    -------
    ``ginga.rv.Channel.Channel``
        The channel.
    """
    if clear:
        viewer.clear_all()

    ch = viewer.channel(chname)
    image = SlitImage(wav_np=waveimg, rms_np=rms_img, logger=viewer.shell.logger)
    image.load_data(inp)
    image.set(name=chname, path=None)
    # These commands set up the viewer. They can be found at
    # ginga/ginga/ImageView.py
    fi = ch.fitsimage
    with fi.suppress_redraw:
        viewer.shell.add_image(chname, image, chname=chname)
        clear_overlays(viewer, ch)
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

    if mask_rgba is not None:
        show_mask_rgba(viewer, ch, mask_rgba)

    viewer.pending = True
    return ch


def show_mask_rgba(viewer, ch, rgba):
    """
    Overlay the image constructed by
    :func:`pypeit.display.display.mask_flags_rgba`, with a legend.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer.
    ch : ``ginga.rv.Channel.Channel``
        The channel.
    rgba : :class:`numpy.ndarray`
        The RGBA image.
    """
    dc = get_canvas_types()
    _add(viewer, ch, dc.Image(0, 0, RGBImage(data_np=rgba), flipy=False))

    # Legend
    legend = [('BPM', 'magenta'), ('CR', 'cyan'), ('EXTRACT', 'red'), ('OTHER', 'yellow')]
    labels = [
        dc.Text(
            10, 20 + 20*i, label, color=color, fontsize=14, coord='window', bgcolor='black',
            bgalpha=0.6
        ) for i, (label, color) in enumerate(legend)
    ]
    _add(viewer, ch, dc.CompoundObject(*labels))


def show_points(
    viewer, ch, spec, spat, color='cyan', legend=None, legend_spec=None, legend_spat=None
):
    """
    Plot points; see :func:`pypeit.display.display.show_points`.
    """
    dc = get_canvas_types()
    objs = [
        dc.Point(float(_spat), float(_spec), 2, style='plus', color=color)
        for _spat, _spec in zip(spat, spec)
    ]
    if legend is not None:
        spec_label = np.mean(np.array(spec)) if legend_spec is None else legend_spec
        spat_label = (np.mean(np.array(spat)) + 30) if legend_spat is None else legend_spat
        objs += [dc.Text(float(spat_label), float(spec_label), legend, color=color, fontsize=20)]
    _add(viewer, ch, dc.CompoundObject(*objs))


def show_text(viewer, ch, spat, spec, text, color='cyan', fontsize=20):
    """
    Write text on an image; see :func:`pypeit.display.display.show_text`.
    """
    dc = get_canvas_types()
    _add(viewer, ch, dc.Text(float(spat), float(spec), text, color=color, fontsize=fontsize))


def _edge_overlay(ch, x, y, rotate=False, pstep=50, **kwargs):
    """
    Construct the overlay with a set of slit edges.

    Parameters
    ----------
    ch : ``ginga.rv.Channel.Channel``
        The channel.
    x, y : :class:`numpy.ndarray`
        Spatial and spectral positions of the edges.
    rotate : :obj:`bool`, optional
        Swap the image axes.
    pstep : :obj:`int`, optional
        Minimum step between the points that are drawn.
    **kwargs
        Other arguments of
        :class:`~pypeit.display.viewer.overlays.TraceOverlay`.

    Returns
    -------
    :class:`~pypeit.display.viewer.overlays.TraceOverlay`
        The overlay.
    """
    _x, _y = np.broadcast_arrays(x, y)
    if rotate:
        _x, _y = _y, _x
    return TraceOverlay(
        _x, y=_y, min_stride=pstep, rot_deg=0. if rotate else 90., what='slit edges',
        owner=ch.fitsimage, **kwargs
    )


def show_slits(
    viewer, ch, left, right, slit_ids=None, left_ids=None, right_ids=None, maskdef_ids=None,
    spec_vals=None, rotate=False, pstep=50, clear=False, synced=True, tagpfx=TAG_PREFIX
):
    """
    Plot slit edges; see :func:`pypeit.display.display.show_slits`.
    """
    # Only redraw the channel once all the overlays have been added
    with ch.fitsimage.suppress_redraw:
        _show_slits(
            viewer, ch, left, right, slit_ids=slit_ids, left_ids=left_ids, right_ids=right_ids,
            maskdef_ids=maskdef_ids, spec_vals=spec_vals, rotate=rotate, pstep=pstep,
            clear=clear, synced=synced, tagpfx=tagpfx
        )


def _show_slits(
    viewer, ch, left, right, slit_ids=None, left_ids=None, right_ids=None, maskdef_ids=None,
    spec_vals=None, rotate=False, pstep=50, clear=False, synced=True, tagpfx=TAG_PREFIX
):
    """
    Add the slit overlays to a channel; see :func:`show_slits`.
    """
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
            raise PypeItError(
                'Input left and right traces must have the same shape if they have been '
                'synchronized into slits.'
            )
        if left_ids is not None or right_ids is not None:
            log.warning('For showing synced edges, left and right ID numbers are ignored.')
        nslits = _left.shape[1]
        _slit_ids = np.arange(nslits) if slit_ids is None else np.atleast_1d(slit_ids)
        if len(_slit_ids) != nslits:
            raise PypeItError('Incorrect number of slit IDs provided.')
        _maskdef_ids = (
            None if maskdef_ids is None or np.asarray(maskdef_ids).size != nslits
            else np.atleast_1d(maskdef_ids)
        )
    else:
        _left_ids = -np.arange(nleft) if left_ids is None else np.atleast_1d(left_ids)
        if len(_left_ids) != nleft:
            raise PypeItError('Incorrect number of left IDs provided.')
        _right_ids = -np.arange(nright) if right_ids is None else np.atleast_1d(right_ids)
        if len(_right_ids) != nright:
            raise PypeItError('Incorrect number of right IDs provided.')

    if clear:
        clear_overlays(viewer, ch)

    # Edges
    kwargs = dict(rotate=rotate, pstep=pstep, fontsize=20.)
    _add(
        viewer, ch, _edge_overlay(
            ch, _left, y, colors='green', labels=None if synced else [f'S{i}' for i in _left_ids],
            label_colors='aquamarine', label_offset=(12., 0.), **kwargs
        ), tagpfx=tagpfx
    )
    _add(
        viewer, ch, _edge_overlay(
            ch, _right, y, colors='magenta',
            labels=None if synced else [f'S{i}' for i in _right_ids], label_offset=(-12., 0.),
            **kwargs
        ), tagpfx=tagpfx
    )

    # Plot slit labels, if synced
    if synced:
        _slit_id_loc = _left + 0.45*(_right - _left)
        # NOTE: The labels are rotated by 90 deg, so they extend upward from
        # their anchor.  The slit and slitmask IDs are placed below the center
        # of the visible part of the slit, where they do not overlap the
        # object names drawn by show_trace.
        _add(
            viewer, ch, _edge_overlay(
                ch, _slit_id_loc, y, draw_lines=False, labels=[f'S{i}' for i in _slit_ids],
                label_colors='aquamarine', label_offset=(0., -100.), **kwargs
            ), tagpfx=tagpfx
        )
        if _maskdef_ids is not None:
            _add(
                viewer, ch, _edge_overlay(
                    ch, _slit_id_loc, y, draw_lines=False, labels=[f'{i}' for i in _maskdef_ids],
                    label_colors='cyan', label_offset=(0., -220.), **kwargs
                ), tagpfx=tagpfx
            )


def show_trace(
    viewer, ch, trace, trc_name=None, maskdef_extr=None, manual_extr=None, clear=False,
    rotate=False, pstep=3, yval=None, color='blue', tagpfx=TAG_PREFIX
):
    """
    Plot object traces; see :func:`pypeit.display.display.show_trace`.
    """
    if clear:
        clear_overlays(viewer, ch)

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

    overlay = TraceOverlay(
        x, y=y, colors=colors, labels=_trc_name, label_colors=label_colors, fontsize=17.,
        rot_deg=0. if rotate else 90., min_stride=pstep, what='object traces', note_index=1,
        owner=ch.fitsimage
    )
    _add(viewer, ch, overlay, tagpfx=tagpfx)
    if not rotate:
        overlay.enable_hover(ch.fitsimage)


def show_tilts(
    viewer, ch, tilt_traces, yoff=0., xoff=0., points=True, pstep=3, clear_canvas=False,
    tagpfx=TAG_PREFIX
):
    """
    Plot the arc tilts; see :func:`pypeit.display.display.show_tilts`.  Here,
    ``tilt_traces`` is a dictionary with the first row of the table of tilts.
    """
    # Only redraw the channel once all the overlays have been added
    with ch.fitsimage.suppress_redraw:
        _show_tilts(
            viewer, ch, tilt_traces, yoff=yoff, xoff=xoff, points=points, pstep=pstep,
            clear_canvas=clear_canvas, tagpfx=tagpfx
        )


def _show_tilts(
    viewer, ch, tilt_traces, yoff=0., xoff=0., points=True, pstep=3, clear_canvas=False,
    tagpfx=TAG_PREFIX
):
    """
    Add the tilt overlays to a channel; see :func:`show_tilts`.
    """
    if clear_canvas:
        clear_overlays(viewer, ch)

    dc = get_canvas_types()

    # Plot traced tilts
    if 'goodpix_tilt' in tilt_traces.keys() and tilt_traces['goodpix_tilt'].size > 0 and points:
        _add(
            viewer, ch,
            MarkerOverlay(
                tilt_traces['goodpix_spat'] + xoff, tilt_traces['goodpix_tilt'] + yoff,
                color='cyan', owner=ch.fitsimage
            ), tagpfx=tagpfx
        )

    # Plot the 2D fitted tilts
    # loop over each line, this allows to use type='path' and therefore a faster plotting
    if 'good2dfit_lid' in tilt_traces.keys():
        lid = tilt_traces['good2dfit_lid']
        spat = tilt_traces['good2dfit_spat'] + xoff
        tilt = tilt_traces['good2dfit_tilt'] + yoff
        # Group the points by line (keeping their order within each line)
        srt = np.argsort(lid, kind='stable')
        _, start = np.unique(lid[srt], return_index=True)
        lines = [
            (x[::pstep], y[::pstep])
            for x, y in zip(np.split(spat[srt], start[1:]), np.split(tilt[srt], start[1:]))
        ]
        if len(lines) > 0:
            _add(
                viewer, ch, PolylineOverlay(lines, color='blue', linewidth=1, owner=ch.fitsimage),
                tagpfx=tagpfx
            )

    # Now plot the masked traces and the rejected 2D fits
    # masked traces
    if 'badpix_tilt' in tilt_traces.keys() and tilt_traces['badpix_tilt'].size > 0:
        _add(
            viewer, ch,
            MarkerOverlay(
                tilt_traces['badpix_spat'] + xoff, tilt_traces['badpix_tilt'] + yoff, color='red',
                owner=ch.fitsimage
            ), tagpfx=tagpfx
        )
    # rejected fit
    if 'bad2dfit_tilt' in tilt_traces.keys() and tilt_traces['bad2dfit_tilt'].size > 0:
        _add(
            viewer, ch,
            MarkerOverlay(
                tilt_traces['bad2dfit_spat'] + xoff, tilt_traces['bad2dfit_tilt'] + yoff,
                color='yellow', owner=ch.fitsimage
            ), tagpfx=tagpfx
        )

    # Add text
    text_str = ['Masked pixel', 'Rejected in fit', 'Good tilt fit']
    text_color = ['red', 'yellow', 'blue']
    if points:
        text_str += ['Good pixel']
        text_color += ['cyan']
    _add(
        viewer, ch,
        dc.CompoundObject(
            *[
                dc.Text(
                    10, 20 + 20*i, s, color=c, fontsize=14, coord='window', bgcolor='black',
                    bgalpha=0.6
                ) for i, (s, c) in enumerate(zip(text_str, text_color))
            ]
        ), tagpfx=tagpfx
    )
