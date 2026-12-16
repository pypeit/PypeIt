
.. include:: ../include/links.rst

.. _ginga_displays:

**************
Ginga Displays
**************

All `ginga`_ displays are shown in the *PypeIt viewer*, a `ginga`_ window that
runs in its own process; see :ref:`pypeit_ginga_viewer` for how users interact
with it.  This page describes how it works and how to add new displays.

How the scripts and the viewer communicate
==========================================

The display scripts (e.g., ``pypeit_show_2dspec``) do not read or display any
data.  They send their command-line arguments to the viewer with
:func:`pypeit.display.remote.send_command`, as one line of JSON, through a local
network port.  The viewer reads the files on a separate thread, shows them, and
the script reports any warnings or errors in the terminal.  Only connections
from the same computer are accepted.

A viewer listens on the first free port between 9919 and 9928, and the scripts
search these ports for a viewer that belongs to the same user.  If there is
none, they start one by running ``pypeit_ginga`` in a new process.  The
``--port`` option overrides the search, which allows users to have more than one
viewer.

The viewer must run the same version of PypeIt as the scripts, which log a
warning otherwise.  The messages of a viewer started by a script go to the
terminal of that script.

``pypeit_qlview`` is an exception: it runs in a window of its own, which does not
listen on any port.

Adding a display script
=======================

In addition to the steps in :ref:`new_script`:

 * Use :class:`~pypeit.scripts.scriptbase.PypeItDisplayScript` as the base class
   of the script, instead of :class:`~pypeit.scripts.scriptbase.ScriptBase`.  It
   adds the ``--no_clear``, ``--timeout``, and ``--port`` options.

 * The ``main`` function of the script should only call
   :func:`pypeit.display.remote.send_command`; see, e.g.,
   ``pypeit/scripts/chk_edges.py``.

 * Add a function that reads the data and shows them to
   ``pypeit/display/remote_handlers.py``, and include it in ``get_handlers``
   with the name of the command sent by the script.  This function runs on a
   separate thread, so any change to the viewer must be made with
   ``fv.gui_call``.

 * The control panel of each display is a plugin in ``pypeit/display/views.py``.
   Displays without specific options can use ``FileView``.

If several scripts send displays at the same time, the viewer runs them one at a
time.  A display that clears the viewer cancels the ones that are still running
or waiting; with ``--no_clear``, it is shown after them.

Displays from the reduction code
================================

To show something from the reduction code (e.g., with ``run_pypeit --show``), use
the ``show_*`` functions in :mod:`pypeit.display.display`, and then call
:func:`pypeit.display.display.show`:

.. code-block:: python

    from pypeit.display import display

    viewer, ch = display.show_image(image, chname='image')
    display.show_slits(viewer, ch, left, right)
    display.show()

The ``show_*`` functions only record what to show.  ``display.show()`` sends it to
the viewer, using temporary files for the arrays, and waits until the user
presses **Continue**.  Without it, the display only appears when the program
ends.  These displays must only be shown if the user asks for them.

Importing ginga modules
=======================

`ginga`_ must choose its Qt toolkit before any of its GUI or canvas modules (e.g.,
``ginga.GingaPlugin`` or ``ginga.canvas.types.basic``) are imported, and this is
done when the viewer is created.  Never import them at the top of a module that
can be imported before that.  This includes the PypeIt modules that import them:
:mod:`pypeit.display.overlays` and :mod:`pypeit.display.slitwavelength` are
imported by the functions that use them, and the modules with the plugins are
only imported by the viewer.

Keeping the viewer fast
=======================

 * Draw slit edges and traces with ``TraceOverlay``
   (:mod:`pypeit.display.overlays`), which the ``show_slits`` and
   ``show_trace`` functions already use.  It only draws the part of each curve
   in view, with a limited number of points.  If there are too many curves to
   distinguish, it asks the user to zoom in instead.

 * When making several changes to a channel, group them within
   ``fitsimage.suppress_redraw``, so that it is only redrawn once.

 * Only lock together the pan and zoom of the channels of the same display.

Headless runs and tests
=======================

The displays from the reduction code do not wait for the user, and do not start
a viewer, when nobody can press **Continue**: when Qt runs without a display
(e.g., with ``QT_QPA_PLATFORM=offscreen``) and when running under ``pytest``.
Under ``pytest``, they are not sent to the viewer at all.  Tests that need a
viewer can create one in the same process with
:func:`pypeit.display.viewer.get_viewer`.
