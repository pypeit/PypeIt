==========
GTC OSIRIS
==========


Overview
========

This file summarizes several instrument-specific
settings that are related to the GTC/OSIRIS spectrograph.

Common Items
============

Targets centered on chip 2
++++++++++++++++++++++++++

GTC/OSIRIS has two detectors with the object of interest always centered on
chip 2.  For many users this might meaning executing :ref:`run-pypeit` with the
``-d 2`` option, or by setting:

.. code-block:: ini

    [rdx]
        spectrograph = gtc_osiris
        detnum = 2

in your :ref:`pypeit_file`.


Standards taken with wide-slit
++++++++++++++++++++++++++++++

GTC/OSIRIS standards are not taken with the same setup as the science.
The standards are taken with a 2.5" wide slit, so standards are exempted
from the usual criteria for distinguishing unique setups and are simply
included in the setup(s) with the same dispersion element.

MOS fails
+++++++++

MOS setups are prone to failures, particularly when slits are very close
together (which can lead to overlaps that are identified as slits) or very
short.  For overlapping slitlets, one can set:

.. code-block:: ini

    [calibrations]
        [[slitedges]]
            minimum_slit_length = 2.

to avoid these overlapping regions from being identified as slits.

Similarly, short slits which cause problems for flat-fielding,
sky-subtraction or object detection can be ignored by setting the same
parameter to ~4.0

.. TODO: May want to test this again once the new overlap parameter in the
.. EdgeTracePar is available.

Parallactic angle
+++++++++++++++++

The OSIRIS+ headers do not record the parallactic angle, so ``gtc_osiris_plus``
and ``gtc_maat`` compute it at the midpoint of each exposure, from the
``RA``, ``DEC``, ``DATE-OBS`` and ``EXPTIME`` cards.  ``DATE-OBS`` matches the
opening of the shutter; ``MJD-OBS`` is about 36 seconds later.  The angle at
the start of the exposure agrees with the one implied by the rotator cards
(``ROTANG`` and ``IPA``) to better than 0.1 degrees.  For long exposures, the
angle at the midpoint can differ from the start value by several degrees.

``gtc_maat`` uses this angle to correct the differential atmospheric
refraction when building datacubes.  The ``PARANGLE`` card of the spec2d
headers is not read back (it was 0 in spec2d files written by earlier
versions of PypeIt); the angle is always recomputed from the header.  The same
applies to the airmass used for the datacubes, which is also computed at the
midpoint of the exposure, and to the width of the slices.

GTC/MAAT
========

MAAT is the image-slicer IFU of GTC/OSIRIS+.  Use ``spectrograph =
gtc_maat``.

Frame typing
++++++++++++

:ref:`pypeit_setup` identifies MAAT frames by their observing mode (the
``OBSMODE`` card, listed as ``idname`` in the :ref:`pypeit_file`).  It then
selects the calibrations to use for each setup:

- ``bias``: the bias frames, whatever the mask.  These are optional, because
  the bias level is well measured by the overscan.
- ``arc,tilt``: one ``OsirisCalibrationLamp`` frame for each lamp (the
  ``OBJECT`` card; e.g. ``ArcLamp_Ne``), the most recent one.  A repeated arc
  is normally a retake.
- ``pixelflat``: the internal lamp flats (``OsirisSpectralFlat``), which pass
  through MAAT and have the most counts.  Only the frames with the same
  exposure time as the most recent one are used.  Flats with different
  exposure times are combined without scaling, and a sequence repeated with
  another exposure time is normally a retake (e.g. of saturated frames), or
  follows a test sequence.
- ``illumflat``: the dome flats (``OsirisDomeFlat``), selected in the same way.
- ``trace``: a single twilight flat (``OsirisSkyFlat``), the one with the
  longest exposure time (the earliest of these, if several have the same
  exposure time).  If a setup has no twilight flats, the dome flats are used.
- ``science``: all other frames, including standard stars and dedicated sky
  frames, whatever their exposure time.  No frame is typed ``standard``.

All frames other than biases must have been taken through the MAAT mask
(``MASKNAME = MAAT``).  Two kinds of frame are not typed, and are commented
out in the :ref:`pypeit_file`:

- frames taken in ``OsirisDark`` mode, which is also used for manual test
  exposures;
- frames taken with any other mask, e.g. throughput measurements through a
  long slit.

Check the selected frames before running the reduction.  In particular, the
twilight flat should be bright but not saturated.

.. _gtc_maat_wcs:

Astrometry of the datacubes
+++++++++++++++++++++++++++

Datacubes have North up and East to the left, whatever the position angle of
the instrument.  The exceptions are the datacubes at the native sampling (see
:ref:`coadd3d_native`), which keep the axes of the instrument: their WCS
contains the rotation.

**Position angle.**  The position angle of the field is measured from North
through East, along the slices, and the slice number increases toward this
angle minus 90 degrees.  It is ``IPA`` - 127.215 + 1.87 degrees, where ``IPA``
is the instrument position angle in the header, 127.215 degrees is its value
when the detector is aligned with North (according to the WCS in the raw
headers), and 1.87 +/- 0.35 degrees is the measured rotation of the slices from
this direction.  If the rotator is held at a fixed mechanical angle, ``IPA`` is
a copy of the rotator angle (``ROTANG``), not an angle on the sky.  In this
case, ``gtc_maat`` prints a warning and uses ``ROTANG`` + the parallactic angle
+ 180 degrees instead of ``IPA``.

**Scale.**  The slices are 0.316 +/- 0.003 arcsec apart on the sky.

**Position.**  The RA and Dec in the headers are the pointing of the telescope,
which is about 2 arcmin from MAAT.  The coordinates of the datacubes include
the offset between them, which is fixed in the frame of the instrument.  The
coordinates are then as good as the pointing of the telescope: about 1 arcsec
in December 2026, but the errors reached 5 arcsec in October 2026.

These values were measured with the dithers of a star, the images of the lensed
supernova SN2025wny, standard stars, and a *Gaia* star near BD+28 4211, at
several rotator angles, in May, October and December 2026.
