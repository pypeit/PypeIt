.. highlight:: rest

********
APF Levy
********


Overview
========

This file summarizes the APF high resolution spectrometer,
called the Levy after the donors. The spectrometer
is a cross-dispersed echelle spectrograph with a fixed
position for the all of the dispersive elements.
The only important characteristics from a data 
reduction perspective are the length the slit,
which can be either 3 or 8 arc-seconds, and the
binning used on the the detector which cab be
either 1x1 or 2x2.

Frame Types
-----------

There are a set of standard cailibrations frames that 
are acquired each night. These include:
- flat fields with the 8 arc-second long slit (WideFlat)
- dark (Dark)
- arc lamp (ThAr)
- flat fields with the 3 arc-second long slit (NarrowFlat)
- flat field images with the iodine cell in the beam (Iodine)

The arc frames are usually taken with the pinhole, 3 and
8 arc-second long slits. The wide flats are taken
with the 8 arc-second long slit that are 2 arcseconds in width. 
This means they cover pretty much all of the detector. 
These can be use for the trace frames for the 8 arc-second
and for pixel flats for all of the data.
The narrow flats are taken with the 3 arc-second long slit.
These should be used for the trace frames for the 3 arc-second
long slit.

Currently the wide flats are used for the pixel flats for
both the 3 and 8 arc-second long slit data. The narrow flats
are only used for the trace frames for the 3 arc-second
long slit data, while the wide flats are used for the
trace frames for the 8 arc-second long slit data. This should
be handled automatically by PypeIt.


Flat Fielding
-------------

For the flat fields, currently the nightly calibrations
produce 50 "wide flats" but only 12 "narrow flats"
for each calibration run, so there could be twice
as many in total of each.


Slit tracing
------------

Files labeled as narrow flats are used for the
slit tracing for data taken with the 3 arc-second long
slit.

The WideFlat images should also be used for slit tracing
for data taken with the 8 arc-second long slit.

Order identification
~~~~~~~~~~~~~~~~~~~~

The Levy is a fixed-format echelle, so PypeIt identifies each traced order by
matching it to the archived order positions.  The order positions are stable
to about one pixel; this was tested with data from 2018 and 2026.  The APF
defaults therefore require a close match:

.. code-block:: ini

    [calibrations]
        [[slitedges]]
            order_match = 0.003
            add_missed_orders = True

Both ``order_match`` and ``order_offset`` are given as a fraction of the
detector's spatial size.  After trimming, the APF detector is 2048 unbinned
pixels along the spatial axis, so:

.. math::

    {\rm fraction} = \frac{N_{\rm unbinned}}{2048}
                   = \frac{2\,N_{\rm binned}}{2048}

where :math:`N_{\rm binned}` is the number of pixels in 2x2 binned data.  For
example:

=================  ========
Unbinned pixels    Fraction
=================  ========
1                  0.00049
5                  0.0024
6                  0.0029
10                 0.0049
19                 0.0093
20                 0.0098
=================  ========

The default ``order_match`` of 0.003 is therefore about 6 unbinned pixels.
This is less than half of the smallest spacing between orders, about 19
unbinned pixels, so a traced slit can only be matched to one order.

The faint bluest orders are often not detected by the edge tracing.  With
``add_missed_orders = True``, PypeIt inserts any undetected order at its
archived position.  The APF spectrograph class does not provide archived order
widths, so the width of each inserted order is predicted from a fit to the
widths of the orders that were detected and matched.

If the orders in your data are shifted relative to the archived positions,
for example after an instrument intervention, the order matching can fail.
PypeIt then stops with an error saying that no traced slits could be matched
to the expected orders.  In that case, either:

- set ``order_offset`` to the shift, converted to a fraction with the table
  above (see :ref:`edgetracepar` for the sign convention), or
- increase ``order_match`` to allow a looser match.

For example, for a shift of 10 unbinned pixels:

.. code-block:: ini

    [calibrations]
        [[slitedges]]
            order_offset = 0.0049

Measuring the shift
+++++++++++++++++++

PypeIt does not estimate ``order_offset`` for you.  It does, however, measure
the remaining offset after the orders are matched and report it in the log.
To use this to find ``order_offset``:

#. Temporarily increase ``order_match`` so that the orders can be matched
   despite the shift.  Keep it below the smallest order spacing, about 0.0093
   (19 unbinned pixels); a larger value can match each slit to the wrong
   order.  For example:

   .. code-block:: ini

       [calibrations]
           [[slitedges]]
               order_match = 0.008

#. Run only the edge tracing with :ref:`pypeit_trace_edges`, for example:

   .. code-block:: console

       pypeit_trace_edges -f apf_levy_A.pypeit

#. Find the line ``Median offset is X`` in the log.  It is followed by a
   table of the separation between each order and its matched slit, after
   removing the median offset.  These separations should all be close to 0.
   If they are not, the orders were matched to the wrong slits; reduce
   ``order_match`` and try again.

#. Set ``order_offset`` to X plus any ``order_offset`` that was already set
   in step 1, and restore ``order_match`` to its default of 0.003.  For
   example, if ``order_offset`` was not set and the log reports
   ``Median offset is 0.005``:

   .. code-block:: ini

       [calibrations]
           [[slitedges]]
               order_offset = 0.005

The log reports the offset to three decimal places, i.e., to 0.001 or about
2 unbinned pixels.  This is within the default ``order_match`` tolerance.


Wavelength Calibration
----------------------

The wavelength calibration is done using ThAr lamps, which
are also used to compute the Tilt frames.

The wavelength solution, as is standard for PypeIt, is
in vacuum wavelengths. The wavelength solution is computed
using the HARPS line list.

Iodine cell observations are not used for the wavelength
calibration. To correctly use the iodine cell requires 
specialized software which is not supported by PypeIt.

Object detection
----------------

The sky subtraction is turned off by default during the object 
detection step. This can be turned by on by the user
but is not recommend for 3 arc-second slits, only for
8 arc-second slits. 

The pixel sampling is coarse, with the pixels having 
a size of 0.4" in the spatial direction. Typical object
sizes are a full-width at half maximum of  4 pixels 
in the spectrum while a 3 arc-second long slit has 
only 8 pixels in the spatial direction.

For faint objects observed with the 8 arc-second long
slit, turning on the sky subtraction in the object 
detection step may be helpful.
