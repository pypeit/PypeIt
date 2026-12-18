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

**Scale.**  The slices are 0.313 +/- 0.002 arcsec apart on the sky (the design
value is 0.305 arcsec).  This was measured with the atmospheric dispersion of
targets at an airmass of up to 2.1, the dithers of a star, and the images of the
lensed supernova SN2025wny.

**Position.**  The RA and Dec in the headers are the pointing of the telescope,
which is about 2 arcmin from MAAT.  The coordinates of the datacubes include
the offset between them, which is fixed in the frame of the instrument.  The
coordinates are then as good as the pointing of the telescope: about 1 arcsec
in December 2026, but the errors reached 5 arcsec in October 2026.

The position angle and the position were measured with the dithers of a star,
the images of SN2025wny, standard stars, and a *Gaia* star near BD+28 4211, at
several rotator angles, in May, October and December 2026.

.. _gtc_maat_second_order:

Second-order light
++++++++++++++++++

Blue light also arrives in second order, on top of the red light.  With the blue
grisms, which have no order-sorting filter, this contaminates the spectra above
6500 Angstrom (R300B, R500B) or 6300 Angstrom (R1000B).  The red grisms have a
filter that blocks the light below ~4800 Angstrom, so only the wavelengths above
9300 Angstrom (R300R, R500R) or 9100 Angstrom (R1000R) are contaminated.

The second-order light depends on the color of the target.  With R300B, it is
10--45% of the counts of a hot white dwarf (SP0644+375) above 7000 Angstrom, and
2--20% of those of an F subdwarf (SP0946+139).

PypeIt can correct for the second-order light of two grisms.  It is predicted
from the blue light in the same data, with a ratio that was measured with the Hg
lines of the arc lamp, which are seen in both orders:

======  ============================  ============================  ====================
Grism   Hg line (Angstrom)            Seen again at (Angstrom)      Counts, 2nd/1st
======  ============================  ============================  ====================
R300B   3651                          7107                          0.99
R300B   4048                          7934                          0.29
R300B   4360                          8577                          0.12
R1000B  3651                          6897                          1.52
R1000B  4048                          7775                          0.49
======  ============================  ============================  ====================

These ratios are a property of the grism, so they are the same for MAAT and for
the long slit.  In the R1000B arc frames taken between February 2023 and December
2026, they vary by less than 4%.  The correction measured for R300B in December
2026 also predicts the second-order light in a spectrum of G191-B2B that was
taken with a long slit in February 2023, to 7 +/- 4%.  We therefore expect that
the correction is good to better than 10% of the second-order light, if the grism
and the detector do not change.

**Standard stars (OSIRIS+ and MAAT).**  ``pypeit_sensfunc`` subtracts the
second-order light from the spectrum of the standard star, so the sensitivity
function covers 3400--9400 Angstrom with R300B, and 3500--7750 Angstrom with
R1000B:

- The spectrum must include the blue light that arrives in second order.  With
  R300B, it must start at 3350 Angstrom or less (see the ``wave_min`` parameter
  of the datacube).  The R1000B spectra start at 3620 Angstrom, so the
  second-order light at 6300--6830 Angstrom cannot be predicted.  This range is
  not used for the fit.

- The atmospheric refraction displaces the second-order image of the star, by
  0.7 arcsec at an airmass of 1.06 and by 1.6 arcsec at an airmass of 1.3.  The
  extraction aperture must include it, so use a standard star at a low airmass;
  a warning is printed if the displacement is larger than 1.5 arcsec.

- A red standard star is better than a blue one, because the correction is
  smaller.

- The sensitivity function of R300B is a Legendre polynomial of order 18 (see the
  ``polyorder`` parameter in :ref:`sensfuncpar`).  It is stable to better than 1%
  between 3800 and 9200 Angstrom, for standard stars with a S/N of ~100 per
  pixel.  It is less reliable at the ends, where there is little light: the
  uncertainty is 2--10% below 3450 Angstrom and above 9300 Angstrom, and it can
  be larger for faint standard stars.

**Other grisms.**  There is no correction for R500B, R300R, R500R and R1000R.  The
contaminated wavelengths of the standard star are not used, so these wavelengths
are masked in flux calibrated datacubes, and the flux is 0 in flux calibrated
spectra.  With R1000R, the second-order light starts at 9180 Angstrom, and it is
47% (SP0946+139) to 72% (SP0644+375) of the counts at 9500 Angstrom.  It cannot
be predicted from the same data, because it comes from 4790--5080 Angstrom, which
is not on the detector.  To use these wavelengths anyway, set the
``trim_std_pixs`` parameter of ``pypeit_sensfunc`` (see :ref:`sensfuncpar`), which
replaces the wavelength range of the grism.  The fluxes will then be wrong,
because the second-order light of both the standard star and the target is
included.

**Science targets (MAAT).**  By default, the second-order light of your targets
is **not** subtracted.  Their fluxes are then too high at the contaminated
wavelengths: for R300B at 7000--9200 Angstrom, by 12--60% for a hot white dwarf
and by 2--16% for an F star.  To subtract it, add this to your
:ref:`coadd3d_file`:

.. code-block:: ini

    [reduce]
        [[cube]]
            subtract_second_order = True

The second-order light falls on the same position along the same slice as the
blue light, so it is predicted for each pixel of the detector.  This works for
point sources and extended sources, at any airmass.  The noise increases only
slightly (in a 1200 s exposure with R300B, by 4% at 6600--7000 Angstrom, and by
less than 1% at larger wavelengths).  This option can also be used for the datacubes of standard stars (``pypeit_sensfunc`` does not subtract
the second-order light again).  After the datacubes are made, a warning states
whether the second-order light has been accounted for (see
:ref:`coadd3d_warnings`).

**Science targets (long slit and MOS).**  The second-order light is not
subtracted from the spectra of your targets, so the flux calibrated spectra of
blue targets are too bright at the contaminated wavelengths.
