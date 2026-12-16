"""
Show the displays made by the reduction code in another process.

The reduction code records what it shows, and writes it to temporary files; see
:mod:`pypeit.display.display`.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import json
from pathlib import Path

import numpy as np

from pypeit import log
from pypeit.display.viewer.shell import wrap_shell


def _decode(value, directory):
    """
    Decode an argument encoded by
    :func:`~pypeit.display.display.write_recorded`.
    """
    if isinstance(value, list):
        return [_decode(v, directory) for v in value]
    if isinstance(value, dict):
        if '__npy__' in value:
            return np.load(Path(directory) / value['__npy__'], allow_pickle=False)
        if '__dict__' in value:
            return {k: _decode(v, directory) for k, v in value['__dict__'].items()}
    return value


def replay_recorded(viewer, manifest):
    """
    Display the calls recorded in another process.

    Must be called on the ginga GUI thread.

    Parameters
    ----------
    viewer : :class:`~pypeit.display.viewer.shell.GingaShellViewer`
        The viewer to draw in.
    manifest : :obj:`str`, :class:`pathlib.Path`
        The file written by
        :func:`~pypeit.display.display.write_recorded`.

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
        func, chname = call['func'], call['chname']
        kwargs = {k: _decode(v, directory) for k, v in call['kwargs'].items()}
        if chname is None:
            viewer.draw(func, **kwargs)
            if func == 'clear_all':
                chnames = []
            if func == 'show_image' and kwargs['chname'] not in chnames:
                chnames.append(kwargs['chname'])
            continue
        if not viewer.shell.has_channel(chname):
            log.warning(f'Cannot draw {func}: channel {chname} does not exist.')
            continue
        viewer.draw(func, viewer.channel(chname), **kwargs)
    return [chname for chname in chnames if viewer.shell.has_channel(chname)]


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
    args : :class:`argparse.Namespace`
        The arguments.
    job : :class:`~pypeit.display.viewer.jobs.RemoteJob`
        The job running the command.
    """
    fv.gui_call(_replay, fv, args.manifest)
    if args.wait:
        job.wait_for_user(
            message='press Continue to let PypeIt continue' if args.message is None
            else args.message
        )


def _replay(fv, manifest):
    """
    Show recorded displays; see :func:`debug`.  GUI thread.
    """
    viewer = wrap_shell(fv)
    chnames = replay_recorded(viewer, manifest)
    viewer.fit_channels(chnames=chnames)
    if len(chnames) > 0:
        fv.change_channel(chnames[0])
