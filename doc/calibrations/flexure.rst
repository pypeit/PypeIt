
.. include:: ../include/links.rst

.. _flexure:

==================
Flexure Correction
==================

Overview
========

PypeIt can account for :ref:`flexure-spectral` and :ref:`flexure-spatial` in the
instrument.  The former is applied by default while the latter requires extra
care and expertise.

We discuss each in turn.

----

.. _flexure-spatial:

Spatial Flexure
===============

The spatial flexure of a frame is the shift, in spatial pixels, of the slits
in that frame relative to the slit edges traced from the ``trace`` frames.  The
spatial flexure is stored for each slit edge, i.e., as an array with shape
:math:`(N_{\rm slits}, 2)`, where the first (second) column is the shift of the
left (right) edge of each slit.  A positive value means that the slit edges are
shifted towards larger spatial pixel values.

The spatial flexure is determined for a given frame type by setting
``spat_flexure_method = <method>`` in the ``process`` block
of :ref:`processimagespar`, where you should replace ``<method>`` with one of the
following valid methods:

    - ``skip`` - this will skip the spatial flexure correction
    - ``detector`` - this will calculate one spatial flexure value for all slits on the detector
    - ``slit`` - this will calculate the spatial flexure for each slit separately
    - ``edge`` - this will calculate the spatial flexure for each slit edge separately
    - ``leftedge`` - this will calculate the spatial flexure of the left edge of each
      slit, and assign the same value to the right edge
    - ``rightedge`` - this will calculate the spatial flexure of the right edge of each
      slit, and assign the same value to the left edge

Only the slit edges that were traced in the trace frame are used.  Some slit
edges are *inserted* by the slit-edge tracing instead: e.g., if only one edge
of a long slit is on the detector, the other edge is inserted close to the
detector boundary, and if no slit edges are found and ``bound_detector =
True`` (see :ref:`edgetracepar`), the slit is bounded by edges inserted at both
detector boundaries.  The inserted edges are not visible in the frame, so
they are not used to measure the spatial flexure, and they are assigned the
spatial flexure of the other edge of their slit.  If none of the slit edges on
a detector were traced, no spatial flexure is applied, with a warning.  The
slit-edge calibration file records which edges were traced (see
:ref:`slits`).

The algorithm proceeds as follows:

    #. The left (right) slit edges detected in the frame (using a Sobel
       filter, with a detection threshold set by ``spat_flexure_sigdetect``)
       are cross-correlated with the traced left (right) slit edges, within a
       maximum shift of ``spat_flexure_maxlag`` pixels.  The centroid of the
       peak of each cross-correlation provides a (sub-pixel) spatial shift,
       and their average is the single spatial shift for the detector (the
       ``detector`` method).  Both the detected and the traced edges are
       offset from the steepest flux gradient, outwards, by amounts that depend
       on the width of the edges (and on the ``refine_edges`` parameter of
       :ref:`edgetracepar`), so the peaks of the left- and right-edge
       cross-correlations are biased in opposite directions, by up to about a
       pixel; their average cancels these biases, whatever the number of left
       and right edges.  The peak of each cross-correlation, and the fraction
       of the traced left (right) edge pixels that coincide with a detected
       left (right) edge at that peak (see the next step), are printed in the
       log.  If the peaks of the two cross-correlations differ by more than
       2.5 pixels, and fewer than 50% of the traced edge pixels of at least
       one side coincide with a detected edge at its peak, at least one of
       the peaks is spurious (e.g., because the edges of one side are poorly
       detected), and the peak of the cross-correlation of all edges (left
       and right edges together, where a match of a left with a right edge
       counts negatively) is used instead, with a warning.  If at least 50%
       of the edge pixels of both sides are matched, both peaks are genuine:
       the slits in the frame are narrower or wider than the traced slits,
       and the average of the two peaks (the shift of the slit centers) is
       used, with a warning that gives the difference in width.  If no peak
       is found in either
       cross-correlation, or if the peaks are beyond the maximum shift, the
       code assumes there is no spatial flexure and prints a warning.

    #. After shifting the traced slit edges by the measured shift, the code
       calculates the fraction of the traced slit-edge pixels that coincide
       (within 2 pixels) with an edge of the same type (left or right) detected
       in the frame.  This fraction is printed in the log.  If it is less than
       ``spat_flexure_minfrac``, the slit edges are deemed to be undetected,
       and the peak of the cross-correlation is not trusted.  In this case, no
       spatial flexure is applied to the frame for *any* method (the following
       steps are skipped), and a warning is printed.  By default
       (``spat_flexure_minfrac = 0``), this check is disabled: the slit edges
       only appear in the spectral rows where the frame is illuminated, so
       frames with a genuine flexure can have a small fraction (e.g., near-IR
       frames where the slit edges are only visible in the sky lines, or arc
       frames with few lines).

    #. For all other methods, each slit edge is refined, starting from the
       ``detector`` value: the refined edge is at the steepest flux gradient
       across the edge.  The flux near the edge is modeled in each spectral
       row as a step function convolved with a Gaussian (allowing for a
       gradient of the slit illumination), with a common sub-pixel offset for
       all rows, which is constrained to be within :math:`\pm 2` pixels.  If
       the neighbouring slit is only a few pixels away, its facing edge is
       modeled as well, so that its light does not bias the edge.  The
       ``slit`` method uses the average of the left and right edges of each
       slit, and the ``leftedge`` (``rightedge``) method uses the left (right)
       edge for both edges.  Only the spectral rows within the spectral extent
       of the slit and where the edge is on the detector are used (at most
       1000 rows, evenly spaced; fewer rows can miss the brightest rows of
       arc frames, which makes the refined edges less reliable).  An edge is
       refined only if the model is a significant improvement over a
       constant flux in each row (by more than 10 standard deviations), and
       if the (formal) uncertainty of its position is less than 0.1 pixels.
       The model describes continuum-illuminated edges (e.g., in flat-field
       frames) well.  However, in frames whose slit edges are only
       illuminated by emission lines (e.g., the sky lines of science frames),
       the edges of individual slits can be shifted by a pixel or more (e.g.,
       by objects or sky lines near the edges), while the formal uncertainty
       remains small.  For such frames (in particular faint science frames),
       the ``detector`` method is recommended: it is much more precise than
       the refined edges, and its reliability can be checked with
       ``spat_flexure_minfrac``.  Inserted edges are not refined: they are
       assigned the spatial flexure of the other edge of their slit.  If an
       edge cannot be refined (e.g., if no edge is detected, or if the slit is
       excluded from the reduction), the ``detector`` value is adopted for
       that edge.  If fewer than 25% of the traced slit edges can be refined,
       the slit edges are deemed to be undetected (e.g., in a short exposure
       of a standard star, where the sky
       is too faint to show the slit edges, so that the peak of the
       cross-correlation is spurious), and no spatial flexure is applied to
       the frame, with a warning.  The exception is when at least 50% of the
       traced slit-edge pixels are matched at the ``detector`` value (see
       the previous step): the slit edges are then clearly visible, but too
       faint to refine, and the ``detector`` value is adopted for all edges.

    #. If the traced edges on the detector are all on one side of the slits
       (e.g., a long slit cut by the detector boundary, where only one of its
       edges is on the detector), the biases of the first step cannot cancel,
       so the ``detector`` value can be wrong by up to about a pixel.  In this
       case, *all* methods (including ``detector``) refine the traced edges (as
       in the previous step), starting from the ``detector`` value, and each
       slit is assigned the spatial flexure of its traced edge (traced edges
       that cannot be refined are assigned the median of the refined edges),
       with a warning.  If none of the traced edges can be refined, the
       ``detector`` value is adopted if at least 50% of the traced slit-edge
       pixels are matched at that value (as in the previous step); otherwise,
       no spatial flexure is applied.  The result is
       measured relative to the traced edges, so these should be refined to the
       steepest flux gradient (``refine_edges = True``; see below); otherwise,
       the result can be wrong by about a pixel.

    #. Refined edges whose spatial flexure is inconsistent with that of the
       other edges are rejected.  For the left and right edges separately, a
       straight line is fit to the spatial flexure of the refined edges as a
       function of their spatial position, with iterative rejection; an edge
       is rejected if its difference from the fit is larger than 4 times the
       (robust) scatter of the differences, or 0.25 pixels if that is larger
       (provided that at least 5 edges were refined on that side).  The
       spatial flexure of a rejected edge is interpolated from the
       neighbouring edges on the same side, and a warning is printed.

    #. Optionally, the spatial flexure of the left and right slit edges can be
       fit with a polynomial as a function of the spatial position of the
       slits, with an order set by ``spat_flexure_polyord`` (this is only
       relevant for the ``slit``, ``edge``, ``leftedge`` and ``rightedge``
       methods).  Only the edges that were refined (and not rejected) are
       used in the fit, and outliers are rejected.

The spatial flexure is measured relative to the traced (initial) slit edges,
without the padding of the slit edges set by the ``pad`` parameter of
:ref:`edgetracepar`.  The ``slit``, ``edge``, ``leftedge`` and ``rightedge``
methods measure the position of the steepest flux gradient across each edge, so
the traced slit edges should also be at the steepest flux gradient; otherwise,
the frame used to trace the slits would itself have a non-zero spatial flexure.
The slit edges are traced using a signal-to-noise weighted flux gradient, which
places them a fraction of a pixel to about a pixel *outside* the steepest
gradient.  Set ``refine_edges = True`` in :ref:`edgetracepar` to shift each
traced edge to the steepest flux gradient (using the same model of the edge;
the traced edge is kept if an edge cannot be refined).  This is the default for
all ``SlicerIFU`` spectrographs and for Keck/LRIS long slits (whose slits
leave only one edge on each detector; see above), and a warning is printed if
the ``edge``, ``leftedge`` or ``rightedge`` method is used without it.  (The inward shifts of
the two edges of a slit cancel for the ``slit`` method.)  The spatial flexure
is applied wherever the slit edges are used: to construct the slit
images, to evaluate the illumination flat, the wavelength tilts (which are
evaluated at the same relative position along the slit in the frame used to
determine the tilts), and the wavelength image, for sky subtraction and
extraction, and to construct datacubes (see :ref:`coadd3d_spatflex`).  No
image is resampled to account for the spatial flexure.  Instead, the
corrections that are measured in one frame and applied to another frame are
evaluated from their models at the slit edges of that frame: the slit
illumination is evaluated from the spatial b-splines of the flat, and the
relative spectral illumination of the pixel flat (see ``use_specillum``) from
its curves, which are a function of wavelength, at the wavelength image of the
frame (see :func:`~pypeit.flatfield.FlatImages.fit2specillum`).  The dedicated
sky and scale-correction frames used to construct datacubes are applied pixel
by pixel, provided that their spatial flexure is the same as that of the science
frame to within a tolerance (see :ref:`coadd3d_spatflex`).  The spatial
flexure of each science frame is stored in the ``sci_spat_flexure`` extension
of its :doc:`../out_spec2D` file, and that of the processed calibration frames
(e.g., the arc, tilt, and flat-field images) is stored in their calibration
files.

The spatial flexure can only be determined for frames that are processed using
the slit edges.  It cannot be determined for the ``bias``, ``dark``, ``trace``,
``pinhole``, ``slitless_pixflat``, and ``lampoffflats`` frames; setting
``spat_flexure_method`` to anything other than ``skip`` for these frame types
raises an error.

The spatial flexure of the alignment (``align``) frames, used to construct
datacubes for slicer IFUs, is difficult to determine, so it is not determined
by default.  If it is requested (by setting ``spat_flexure_method`` in the
``alignframe`` block), it is stored with the alignment traces, and the traces
are shifted by the spatial flexure of each science frame *relative* to that of
the alignment frame when constructing datacubes.  Otherwise, the alignment
frame is assumed to have no spatial flexure relative to the slits.

.. note::

    The ``spat_flexure_method`` parameter replaces the ``spat_flexure_correct``
    parameter used by previous versions of PypeIt.  Use
    ``spat_flexure_method = detector`` instead of ``spat_flexure_correct =
    True``, and ``spat_flexure_method = skip`` instead of
    ``spat_flexure_correct = False``.

We have made our own determinations for which instruments to enable this as the
default. Inspect the :ref:`instr_par` list to see if your instrument is included
(search for the value of ``spat_flexure_method``). We recommend that you use the
``detector`` method for most instruments, unless you have good reason to believe
that the spatial flexure is different for different slits or slit edges. Also note
that some spectrographs post-process the spatial flexure values when using the ``slit``
or ``edge`` methods (e.g. perform a linear fit to the spatial flexure values) to improve
the result. Consult the documentation for your instrument to see if this is the case.
A QA plot is generated for each frame for which the spatial flexure correction
is applied. We recommend the user to inspect these plots to ensure the flexure
correction is reasonable. See :ref:`qa-spat-flex` for more information.

Depending on what frame types you choose to correct, the
code will behave somewhat differently.  Here we describe
the options in increasing complexity.

Science/Standard Only
---------------------

Most users may wish to only correct for flexure when
processing standard and science frames.
If you wish to turn on this correction
add this to your PypeIt file:

.. code-block:: ini

    [scienceframe]
        [[process]]
            spat_flexure_method = detector
    [calibrations]
        [[standardframe]]
            [[[process]]]
                spat_flexure_method = detector

This will:

    - Calculate a spatial offset for each science/standard frame from the slits

    - Apply this correction for the illumination flat

    - Apply this correction prior to sky subtraction and extraction


Tilts only
----------

To apply the correction only to your "tilts" image, you would instead add the
following to your :doc:`../pypeit_file`:

.. code-block:: ini

    [calibrations]
        [[tiltframe]]
            [[[process]]]
                spat_flexure_method = detector

This will:

    - Calculate a spatial offset between the trace flats and the tilt image

    - Construct the tilt solution in that frame

    - Apply an offset to generate tilts and wavelengths for the associated
      science/standard images

The tilts of a frame are evaluated at the spatial flexure of that frame
relative to the tilt frame.  A frame whose spatial flexure is not determined
(``spat_flexure_method = skip``, the default for standard frames) is assumed to
have no spatial flexure relative to the traced slit edges, so its tilts are
shifted by the spatial flexure of the tilt frame.  If such a frame was taken
with the same spatial flexure as the tilt frame, also determine its spatial
flexure (e.g., in the ``[[standardframe]]`` block), or provide it as a manual
correction (see below).

.. _flexure-spatial-manual:

Manual correction
-----------------

If the automated cross-correlation fails for a given frame (or you simply
know the offset better than the code does), you can supply the spatial
flexure shift yourself via the ``shift`` column in the data block of your
:doc:`../pypeit_file`.  Running :ref:`pypeit_setup` with the ``-f``
(``--flexure``) option includes this column in the generated pypeit file:

.. code-block:: console

    pypeit_setup -r /path/to/raw -s shane_kast_blue -c A -f

The column is blank by default, meaning no manual correction: the
automatically computed value (if ``spat_flexure_method`` is not ``skip``)
is used.  Set the column to any number (in pixels, including ``0.0``) for
a given frame to override the automatic determination for that frame.  The
manual value is applied even if ``spat_flexure_method = skip`` for that frame
type, and it is applied as a single shift to both edges of every slit.  This
works for any frame type that is processed using the slit traces, i.e.,
science, standard, and background frames, as well as arc, tilt, and flat-field
(pixel, illumination, and lamp-off) calibration frames.  Values set for frames
that are processed without the slit traces (e.g., the trace frames used to
define the slits) are ignored.  The spatial flexure QA plot (see
:ref:`qa-spat-flex`) is also generated for each frame with a manual
correction, so that you can check that the correction has been applied as
intended.

.. code-block:: console

    filename |                 frametype | ... | shift
    b27.fits |                   science | ... |   2.5
    b28.fits |                   science | ... |
     b1.fits |                  arc,tilt | ... |

Here, ``b27.fits`` is reduced with a fixed spatial flexure of 2.5 pixels,
while frames with a blank ``shift`` entry (e.g. ``b28.fits``) use the
default behavior.

----

.. _flexure-spectral:

Spectral Flexure
================

PypeIt calculates the spectral flexure correction, as a single pixel shift,
by performing a cross-correlation between an extracted sky spectrum and an archived sky spectrum.
This is then imposed on the wavelength solution with simple linear interpolation.

To enable this correction the parameter ``spec_method`` in :ref:`flexurepar`
should be set to ``boxcar`` or ``slitcen``. The default for most spectrographs
is ``spec_method = skip``, i.e., no spectral flexure correction is performed.
Inspect the :ref:`instr_par` list to see if spectral flexure is preformed by
default for your instrument (i.e., search for the value of ``spec_method`` in
the ``[flexure]`` parameter block).

If ``spec_method = boxcar`` (recommended) the observed sky spectrum flux is boxcar extracted,
while the spectrum wavelength is taken from the extracted 1D object. If no objects have been
extracted, set ``spec_method = slitcen``, which uses a spectrum extracted from the center of
each slit.  For both methods, a global shift is first measured for each slit, before the
objects are extracted, from the sky spectrum extracted at the center of the slit with a
boxcar of radius ``boxcar_radius`` (in arcsec; see :ref:`extractionpar`).  With
``spec_method = boxcar``, this shift is then refined for each extracted object.

For the archived sky spectrum, generally, the Paranal sky spectrum
(``paranal_sky.fits``) is used by default. However, this is different for Kast
blue and LRIS blue where ``sky_kastb_600.fits`` and ``sky_LRISb_600.fits`` are
respectively used (see `Alternate sky models`_ for all sky models).

Narrow sky emission lines dominate the analysis, but other features
can affect the cross-correlation.

Because the correction relies on sky emission lines, it is not reliable for
frames whose sky has no such lines, e.g., frames taken in twilight, where the
sky is dominated by scattered sunlight.  The code does not check whether the
peak of the cross-correlation is real, so these frames can be assigned
spurious shifts of up to ``spec_maxshift`` pixels without a warning.  For such
frames, set ``spec_method = skip`` and rely on the wavelength solution of the
arc frames, or check the result against known absorption features (e.g., the
solar H\ :math:`\alpha` line and the Ca II triplet).

The maximum allowable spectral shift (in pixels) is set using the ``spec_maxshift``
:ref:`flexurepar`, where the default is 20 pixels.  If a spectrum
is measured to have a shift greater than this value, the parameter ``excessive_shift``
determines how the code responds.  The default value ``use_median`` allows the code to use
the median flexure shift among all the objects in the same slit (if more than one object is detected)
or among all the other slits. If a median value is not available, the flexure correction
will not be applied to this spectrum. Optionally, the user may specify ``excessive_shift = crash``
to cause the code to stop execution with an error or ``excessive_shift = set_to_zero``
to allow the code to continue executing while skipping flexure correction (for this object)
by setting the shift to zero or ``excessive_shift = continue`` to utilize the large shift value.
This feature is included *caveat emptor*, and the user should carefully examine the
flexure QA PNG images (``QA/PNGs/<objname>_global_<DET>_<SLIT>_spec_flex_corr.png``
and similar) to be sure excessive flexure shift is not a spurious result of low
signal-to-noise in the sky background before using the ``continue`` option.


Algorithm
---------

The basic algorithm may be summarized as follows:

1. Identify the overlapping wavelength range between data and archived sky.

2. Rebin the archived sky spectrum onto the overlapping wavelength range.

3. Smooth the sky spectrum to the resolution of the data, if the archive
   has higher spectral resolution (preferred).

4. Normalize each spectrum to unit average sky counts

5. Subtract a bspline continuum from each

6. Perform a cross-correlation

7. Fit the cross-correlation with a parabola to find center

8. Apply shift


.. _alternate_sky_models:

Alternate sky models
--------------------

You may find that the default sky models are not the best suited 
for your data.  If so, there is a script that allows the user to plot the 
extracted sky spectrum for their data against any of the sky models 
in the PypeIt archive.

The script usage can be displayed by calling the script with the
``-h`` option:

.. include:: ../help/pypeit_compare_sky.rst

As noted above, the Paranal sky model is the default reference.
Presently, we are finding that the sky spectrum at Mauna Kea (measured
with LRIS) is sufficiently variable and dark
that a robust solution is challenging.
Fair results are achieved by using the instrument-specific sky spectra
in the `LowRedux`_ package. The best practice currently is to use the one 
that best matches as an optional parameter

The models supplied with PypeIt are (see `here
<https://github.com/pypeit/PypeIt/tree/release/pypeit/data/sky_spec>`__),

+---------------------------------------+-----------------------------------------------------------------------------------+
| Filename                              | Description                                                                       |
+=======================================+===================================================================================+
| ``paranal_sky.fits``                  |  Description to come                                                              |
+---------------------------------------+-----------------------------------------------------------------------------------+
| ``sky_LRISb_400.fits``                |  Mauna Kea sky observed with LRISb and the 400/3400 grism                         |
+---------------------------------------+-----------------------------------------------------------------------------------+
| ``sky_LRISb_600.fits``                |  Mauna Kea sky observed with LRISb and the 600/4000 grism [Default for lris_blue] |
+---------------------------------------+-----------------------------------------------------------------------------------+
| ``sky_kastb_600.fits``                |  Mt. Hamilton sky observed with Kastb and the 600 grism [Default for kast_blue]   |
+---------------------------------------+-----------------------------------------------------------------------------------+
| ``sky_LRISr_600_7500_5460_7950.fits`` |  Description to come                                                              |
+---------------------------------------+-----------------------------------------------------------------------------------+

.. _pypeit_multislit_flexure:

pypeit_multislit_flexure
------------------------

We have also implemented a method to calculate a flexure
correction across multiple detectors, i.e. with an expanded wavelength coverage.
In contrast to the standard approach that estimates and applies a single 
pixel shift for the entire spectrum, this technique fits for a linear
correction with wavelength.

Thus far, it has only been developed and fine-tuned for the 
1200 line grating of Keck/DEIMOS.  It is unlikely to work very
well for wavelengths much blueward of 6000 angstrom (where sky emission
lines are sparse).

Briefly, this algorithm:

1. Match slits across pairs of red/blue detectors

2. Measure the centroids of select sky lines

3. Fit the flexure solutions, slit by slit

4. Fit a 2D solution to all of the slits

5. Write output, including QA

6. The user then needs to read in the output and apply it to their spectra with their own custom code.

Future work may combine this approach with the standard (e.g. 
implement cross-correlation with a stretch).

If you wish to adopt this approach (not recommended for most users), there are
several key steps:

First, modify your :doc:`../pypeit_file` to turn off the standard flexure *and*
to avoid the vacuum frame:

.. code-block:: ini

   [flexure]
      spec_method = skip 
   [calibrations]
      [[wavelengths]]
         refframe = observed

Second, generate a `Flexure File`_ as described below.

Last, run the ``pypeit_multislit_flexure`` script.
The script usage can be displayed by calling the script with the
``-h`` option:

.. include:: ../help/pypeit_multislit_flexure.rst

and a typical call looks like:

.. code-block:: bash

   pypeit_multislit_flexure file.flex out_root

where ``out_root`` is the prefix for the FITS file generated that
contains the flexure solution for all of the slits.  

.. _flexure_file:

Flexure File
++++++++++++

After running PypeIt with the standard call, construct a simple 
`Flexure File`_ ,which is a type of :ref:`input_files`.
It has a (required) :ref:`parameter_block` that must specify
the spectrograph name and a (required) :ref:`data_block`
that provides the table of files to process.

Here is an example file:

.. code-block:: console

   # User-defined execution parameters
   [rdx]
   spectrograph = keck_deimos

   flexure read
   filename
   Science/spec1d_DE.20100913.22358-CFHQS1_DEIMOS_20100913T061231.334.fits
   flexure end

As desired, you can modify the 
:ref:`flexurepar` in the top block.

.. _flexure_output_file:

Output File
+++++++++++

The output file produced by `pypeit_multislit_flexure`_ is named
``${outroot}${target}_${filename}.fits``, where

- ``outroot`` is the 2nd command-line argument (see above)

- ``target`` is pulled from the header of the first ``spec1d`` file in the
  :ref:`flexure_file` (the TARGET header keyword must exist)

- ``filename`` is parsed from the FILENAME header keyword:

  .. code-block:: python

    filename = header['FILENAME'].split('.')[2]

The file has the following two extensions:

=====================  ==============================  =========  ==========================================================================
HDU Name               HDU Type                        Data Type  Description                                                                                                  
=====================  ==============================  =========  ==========================================================================
``PRIMARY``            `astropy.io.fits.PrimaryHDU`_   ...        Empty data HDU.  Contains basic header information.                                                          
``FLEXURE``            `astropy.io.fits.BinTableHDU`_  ...        All data from the :class:`~pypeit.multislit_flexure.MultiSlitFlexure` datamodel
=====================  ==============================  =========  ==========================================================================

Inspecting
==========

PypeIt provides the ``pypeit_chk_flexure`` script to inspect both the
spatial and spectral flexure corrections.

The script usage can be displayed by calling the script with the
``-h`` option:

.. include:: ../help/pypeit_chk_flexure.rst

The script takes as input one or multiple `spec2d*.fits` or `spec1d*.fits` files
and print to screen the flexure correction applied to each file.

Here is a typical call to print the spatial flexure correction:

.. code-block:: console

    pypeit_chk_flexure Science/spec2d_r230417_01033-frb22022_LRISr_20230417T082242.672.fits --spat

and to print the spectral flexure correction:

.. code-block:: console

    pypeit_chk_flexure Science/spec1d_r230417_01033-frb22022_LRISr_20230417T082242.672.fits --spec

