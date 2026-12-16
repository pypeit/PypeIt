.. include:: include/links.rst

.. _spec1d_viewer:

=============
Spec1D Viewer
=============

Overview
========

The Spec1D viewer is a `ginga`_ plugin, ``Spec1dView``, for inspecting the 1D
spectra in a PypeIt ``spec1d`` file (see :doc:`out_spec1D`).  It plots the
extracted spectrum of one object at a time, and lets you:

- step through the objects (extensions) in the file;
- switch between the optimal (``OPT``) and boxcar (``BOX``) extractions;
- show the flux-calibrated spectrum, if the file has one;
- zero the pixels that PypeIt masked;
- show or hide the error spectrum;
- smooth the spectrum;
- overlay a line list at a chosen redshift;
- fit a Gaussian line to a region of the spectrum.

The plugin is used by the :doc:`quicklook_viewer` to show the result of a
reduction, and by the :ref:`pypeit_show_1dspec` script.  It only reads
``spec1d`` files; it does not read the output of
:ref:`pypeit_coadd_1dspec <coadd1d>`.

.. figure:: figures/qlview_figures/qlview_spec1D_LRISR.png
   :alt: The Spec1D viewer showing an extracted spectrum
   :width: 60%

   The Spec1D viewer, opened from the quicklook viewer, showing the spectrum
   extracted from Keck/LRIS red slit S1706.  The control panel is on the
   right, and the plot on the left.

----

Opening the Viewer
==================

From the quicklook viewer
-------------------------

When a quicklook reduction finishes, press the "Show 1D" button in its entry in
the quicklook viewer's reduction list (see :ref:`qlview-workflow`).  The
``spec1d`` file opens in a new channel named ``Spec1D_<reduction>``, with the
Spec1D viewer started on it.  Each reduction gets its own channel, so several
spectra can be compared by switching channels.  If the reduction used
"CoAdd2D", the "Show CoAdd2D" button opens the coadded ``spec1d`` file the
same way.

The viewer starts on the first object, with the optimal extraction, counts
(not fluxed), and no masking.

From the command line
---------------------

The :ref:`pypeit_show_1dspec` script opens a ``spec1d`` file in a channel
named ``Spec1d``, starting Ginga if it is not running.  Its options choose the
starting state of the viewer:

- ``--exten N`` selects the object by its extension number, counted from 1
  (default: 1); ``--obj NAME`` selects it by its name, e.g.
  ``SPAT0424-SLIT0000-DET01``.  Use ``--list`` to print the names without
  opening the viewer.
- ``--extract BOX`` starts with the boxcar extraction (default: ``OPT``).
- ``--flux`` starts with the flux-calibrated spectrum.
- ``-m`` (``--unmasked``) starts with the masked pixels shown; by default
  the script starts with them zeroed (see `Controls`_).

For example:

.. code-block:: console

    pypeit_show_1dspec Science/spec1d_b27-J1217p3905_KASTb_20150520T045733.560.fits --exten 1

Note that the defaults differ: the script starts with the masked pixels
zeroed, and the quicklook viewer starts with them shown.

From the Ginga menu
-------------------

The plugin can also be started on any channel with Ginga's "Operation"
button, below the image, under "PypeIt > Spec1dView".  Type the path of a ``spec1d`` file in the
"1D file" entry and press "Set" or Enter.

----

Controls
========

The control panel has two groups of controls, a smoothing toolbar, and a
result box.  Every change replots the spectrum at once.

File
----

1D file
    The path of the ``spec1d`` file shown.  Enter another path and press
    "Set" (or Enter) to load it.

Extensions
    The number of objects in the file.

Extension
    The object to plot, by name (e.g. ``SPAT0424-SLIT0000-DET01``).  The name
    is also shown in the plot title.  See :ref:`spec1d-naming` for how the
    names are constructed.

Extraction
    ``OPT`` (optimal) or ``BOX`` (boxcar).  If the object has only one of the
    two, that one is selected and the control is disabled.

Fluxed
    ``True`` plots the flux-calibrated spectrum (the ``OPT_FLAM`` or
    ``BOX_FLAM`` column), ``False`` the spectrum in counts.  The control is
    disabled if the file has not been flux calibrated (see :doc:`fluxing`).

Masked
    ``True`` sets the flux and error of every pixel that PypeIt masked (the
    ``OPT_MASK`` or ``BOX_MASK`` column) to zero; the pixels are still
    plotted.  ``False`` plots all pixels as they are.

Plot Error
    Also plot the 1-sigma error spectrum, in red.  The spectrum itself is
    black.

Lines
-----

Z
    The redshift used to place the line list.  Type a value and press "Set"
    (or Enter).

Line lists
    A list of lines to mark on the plot: ``None`` (the default) or one of
    PypeIt's built-in lists, ``AGN``, ``CO``, ``EUV``, ``Galaxy``, ``H2``,
    ``HI``, ``ISM`` and ``Strong``.  Each line in the visible wavelength range
    is drawn in blue at its rest wavelength times :math:`(1+z)`, with its name
    written vertically at about three quarters of the plot height.  The lines
    are redrawn when you zoom or pan.

Smoothing
---------

"Smooth+" convolves the spectrum and its error with a Gaussian.  The first
press uses a FWHM of 1 pixel; each further press adds 0.5 pixel.  "Smooth-"
reduces the FWHM by the same steps, and "No smooth" removes the smoothing.

Result
------

Shows the result of a line fit (see `Fitting a line`_): the center, the
Gaussian sigma and FWHM (in the wavelength units of the plot, Å), and the line
flux.

The "Close" button stops the plugin, and "Help" shows the plugin's built-in
description.

----

Interacting with the Plot
=========================

The plot uses Ginga's ``spec1d`` mode, which is set when the plugin starts.
If the keys stop working, you may have left the mode (e.g., by pressing Esc);
press the space bar and then ``1`` to return to it.  Press ``h`` in the plot
for Ginga's own list of the bindings.

The complete list of mouse and key bindings is given under
:ref:`pypeit_show_1dspec_interact`.  The most useful are:

Zooming and panning
-------------------

- Scroll: zoom in and out.  Ctrl + scroll zooms the X (wavelength) axis only.
- Backquote (`````): fit both axes to the window; ``1`` fits the X axis
  only, and ``2`` the Y axis only.
- ``k`` / ``l``: set the lower / upper wavelength limit to the cursor
  position; ``K`` / ``L`` do the same for the flux.
- The arrow keys pan; Shift + left click or a middle click centers the plot on
  the cursor.

Smoothing keys
--------------

- ``s``: smooth more (as "Smooth+").
- ``a``: smooth less (as "Smooth-").
- ``A``: no smoothing (as "No smooth").

Fitting a line
--------------

1. Put the cursor at the blue edge of the line and press ``[``, then at the
   red edge and press ``]``.  The region is shaded.  Press backslash
   (``\``) to clear it.
2. Press ``f``.  A Gaussian plus a linear continuum is fit to the flux in the
   region.  The fit is drawn in green, its center is marked by a dotted green
   line, and the results are written in the "Result" box.  Only the last fit
   is kept.
3. Press ``c`` to clear the fit.

The fit is made to the spectrum as plotted, so the extraction, fluxing,
masking and smoothing choices all affect it.

----

Object Traces in the Quicklook Viewer
=====================================

When the Spec1D viewer was opened from the :doc:`quicklook_viewer`, the
"Show Traces" button of the same reduction draws the trace of every object on
the raw image.  The object selected in the "Extension" control is drawn in
cyan, and the others in orange; the highlight follows your selection.  This is
a quick way to find which object on the slit is the one you want.  The
highlight only works while the reduction's Spec1D channel is open.
