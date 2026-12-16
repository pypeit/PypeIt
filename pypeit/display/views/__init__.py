"""
The displays of the PypeIt viewer, with one module for each type of data.

Each module reads the data, shows them, and defines the plugin with the control
panel of the display.  The function that makes a display is its *handler*, run
by the :class:`~pypeit.display.viewer.server.PypeItRemote` ginga plugin.

Each handler runs one PypeIt display command inside the PypeIt viewer.  It is
called on a ginga worker thread as ``handler(fv, args, job)``, where ``fv`` is
the ginga reference viewer shell, ``args`` is the :class:`argparse.Namespace` parsed
by the script that sent the command, and ``job`` is the
:class:`~pypeit.display.viewer.jobs.RemoteJob` running it.

A handler must:

    - do file I/O and computation directly, on the worker thread;
    - make every change to the viewer through ``fv.gui_call``;
    - call ``job.check_cancel()`` between steps so that a newer command can
      supersede it;
    - raise :class:`~pypeit.PypeItError` for errors the user should see in the
      terminal.

Warnings logged with the PypeIt logger by the worker thread are reported to
the script that sent the command.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
from pypeit.display.viewer import debug
from pypeit.display.views import calib
from pypeit.display.views import edges
from pypeit.display.views import flats
from pypeit.display.views import images
from pypeit.display.views import spec1d
from pypeit.display.views import spec2d
from pypeit.display.views import tilts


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
        'chk_alignments': calib.chk_alignments, 'chk_edges': edges.chk_edges,
        'chk_flats': flats.chk_flats, 'chk_scattlight': calib.chk_scattlight,
        'chk_tilts': tilts.chk_tilts, 'debug': debug.debug, 'show_1dspec': spec1d.show_1dspec,
        'show_2dspec': spec2d.show_2dspec, 'show_calib': calib.show_calib,
        'show_pixflat': images.show_pixflat, 'view_fits': images.view_fits
    }
