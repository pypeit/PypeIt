"""
Display of the slit edges; see ``pypeit_chk_edges``.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pathlib import Path

from pypeit import edgetrace
from pypeit import log
from pypeit.display import display
from pypeit.display.viewer.panel import PypeItView
from pypeit.display.viewer.slits import SlitTable, find_slits_file, read_slits
from pypeit.display.viewer.state import Overlay, ViewState, display_view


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
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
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
