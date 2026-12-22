
.. include:: ../include/links.rst

.. _mmt_binospec:

************
MMT Binospec
************

Overview
========

This file summarizes several instrument specific
items for the MMTO's Binospec spectrograph.

PypeIt supports Binospec in three modes:

- **Multi-Object Spectroscopy (MOS)**: ``mmt_binospec``
- **Longslit**: ``mmt_binospec`` (auto-detected from the ``MASK`` header keyword)
- **IFU**: ``mmt_binospec_ifu`` (fiber-fed integral field unit)

Setups and Frame Typing
+++++++++++++++++++++++

Unique configurations (setups) are defined by both the grating
(``dispname``, FITS ``DISPERS1``) and the slit mask (``decker``, FITS
``MASK``).  Frames taken with different masks therefore end up in separate
setups (separate ``.pypeit`` files and calibration groups), so that slit
traces, pixel flats, and wavelength solutions are never mixed across
distinct slit-mask geometries.

Pixel flats, trace flats, and illumination flats require the incandescent
flat lamp to be on (FITS ``INCAN`` = ``on``), in addition to the arc lamp
being off (``HENEAR`` = ``off``) and the screen deployed (``SCRN`` =
``deployed``).  Exposures taken with ``INCAN`` = ``off`` are dark/noisy and
are not auto-typed as flats.

Wavelength Calibration
++++++++++++++++++++++

Templates were created in 2023 that cover the usable range for each of the 3
gratings; the 1000 l/mm template was extended in 2026 to support red central
wavelengths.  All wavelengths are vacuum.  The current template coverage is:

==============  ==========================  ==============
Grating         Template file               Range (Å)
==============  ==========================  ==============
270 l/mm        ``mmt_binospec_270.fits``   3825 – 9216
600 l/mm        ``mmt_binospec_600.fits``   4042 – 10047
1000 l/mm       ``mmt_binospec_1000.fits``  3757 – 7211
==============  ==========================  ==============

For the 1000 l/mm grating, central wavelengths from roughly 4500 Å through
6450 Å are covered with full overlap on both detector sides.  Settings near
the blue end of the grating range (e.g. central wavelength ~4000 Å) extend
slightly below the template's blue limit but should still be usable, since
``full_template`` only requires sufficient overlap to anchor the
cross-correlation; better test data are needed to confirm this corner.

Bad pixel mask
++++++++++++++

The static bad pixel mask is loaded from FITS files derived from the IDL
pipeline calibration data (``badpix_binospec.fits`` plus the hard-coded bad
columns and detector trap regions defined in ``bino_mosaic.pro``).  This
adds roughly 12,500 individual bad pixels per detector, along with bad
columns and detector trap region masking, replacing the small set of
hard-coded bad columns previously identified from 2019 flat and bias
observations.  The mask files are distributed with the package as
``static_calibs/mmt_binospec/bpm_binospec_det{1,2}.fits.gz``.

Cosmic-ray cleanup for arc and tilt frames
++++++++++++++++++++++++++++++++++++++++++

For Binospec arc and tilt calibrations on both detectors, PypeIt applies
an instrument-specific cosmic-ray cleanup before the wavelength-tilt fit.
The cleanup subtracts a row-local median (default 31-pixel window along
the dispersion axis) and runs LA Cosmic on the residual.  This catches
the body of extended cosmic-ray trails, which standard LA Cosmic's 3x3
Laplacian structurally cannot see on raw arc images.  Without this
cleanup, long trails can be mistaken for tilted arc lines and produce
distorted wavelength images.

The cleanup is tuned via the standard ``[calibrations][arcframe][process]``
and ``[calibrations][tiltframe][process]`` blocks.  Defaults for Binospec
are ``cr_median_width=31``, ``sigclip=10``, ``sigfrac=0.3``, ``objlim=0``,
``lamaxiter=2``, ``grow=2.0``, ``rmcompact=False``.  These can be
overridden in a user ``.pypeit`` file; setting ``cr_median_width=0``
disables the cleanup.

IFU Mode
========

The Binospec IFU is a fiber-fed integral field unit with a hexagonal
lenslet array feeding approximately 360 fibers per side into the
spectrograph.  Each side has 40 dedicated sky fibers located at the
outermost ring of each hexagonal sub-bundle, which are used for sky
subtraction.  The 640 science fibers cover a contiguous 12 x 16 arcsec field
with a pitch of 0.6 arcsec (`Fabricant et al. (2025, PASP, 137, 015002)
<https://doi.org/10.1088/1538-3873/ada701>`__).  See the `Binospec IFU instrument page
<https://www.mmto.org/instrument-suite/binospec/binospec-ifu-information/>`__
for more details on the hardware and observing modes.

IFU data are identified automatically from the FITS header keyword
``MASK = 'IFU'`` and reduced using the ``mmt_binospec_ifu`` spectrograph
class with the ``Fiber`` pypeline.

Unlike the ``SlicerIFU`` pypeline used for slicer-based IFUs, the
``Fiber`` pypeline treats each fiber as a distinct object and performs
1D spectral extraction as part of the standard pipeline run.  This
produces both spec2d and spec1d output files.

Key IFU parameters set by default:

- Joint sky fitting using both the dedicated sky fibers and the science
  fibers (``joint_fit_use_sci = True``); see `Tuning the joint sky fit`_
- Grating-dependent B-spline spacing for sky subtraction:
  1.05 Angstrom (270 gpm), 0.5 Angstrom (600 gpm), 0.35 Angstrom
  (1000 gpm)
- Fiber edge detection tuned for densely-packed traces
  (``edge_thresh = 5``)
- Slit edge tweaking using the gradient method
- Spectral flexure correction disabled (Binospec has active flexure
  control)

For a detailed comparison of the PypeIt and IDL IFU pipeline approaches,
see :ref:`mmt_binospec_pipeline_comparison`.

Reducing IFU data
+++++++++++++++++

IFU data are reduced using the standard ``run_pypeit`` workflow.  PypeIt
will automatically detect IFU frames from the ``MASK = 'IFU'`` header
keyword.  Both detectors (``DET01`` for side A and ``DET02`` for side B)
are processed and written to separate extensions within a single spec2d
output file.

.. code-block:: bash

   pypeit_setup -r /path/to/raw -s mmt_binospec_ifu -c all
   run_pypeit mmt_binospec_ifu_A/mmt_binospec_ifu_A.pypeit

The pipeline produces spec1d files containing one extracted spectrum per
fiber.  Each spectrum is identified by its instrument fiber name (e.g.,
``A1``, ``B1``, ``SKY6-1``) via cross-correlation against a reference
profile.  Both boxcar (``BOX``) and optimal Horne (1986) (``OPT``)
extractions are performed.  The spec1d files can be inspected with
``pypeit_show_1dspec``.

.. note::

   The pipeline wavelength calibration is done independently for each
   fiber, which can be time-consuming (~360 fibers per detector).
   A typical reduction with both detectors takes several hours.

Combination groups and dithering
++++++++++++++++++++++++++++++++

When ``pypeit_setup`` builds the ``.pypeit`` file it automatically assigns
combination groups (``comb_id``) to the science and standard frames from
their pointing pattern, so same-pointing frames coadd and each distinct
dither position reduces to its own spec1d/spec2d.  This removes the need to
edit ``comb_id`` by hand.

PypeIt takes each frame's target coordinates from the catalog
``CATRA``/``CATDEC`` header cards.  The ``RA``/``DEC`` cards are the commanded
pointing of the instrument rotator axis, which is offset from the target by the
instrument offset (``IAZOFF``/``IELOFF``) used to place it on the IFU or long
slit: ~594 arcsec for the IFU, ~337 arcsec for the long slits.  Dithers made
with the instrument offset therefore move ``RA``/``DEC`` but not
``CATRA``/``CATDEC``, so the combination groups are built from the
rotator-axis pointing, recorded as the ``ra_off``/``dec_off`` offset from the
target.  Repeated visits to a position are byte-identical.  Within each setup,
PypeIt clusters
the science/standard pointings and gives every frame within ``0.1`` arcsec of
a cluster a shared ``comb_id``; frames farther apart start a new cluster with
its own ``comb_id``.  Clustering never crosses a setup (grating + mask), so
frames from different configurations are never combined.

This handles the common observing patterns automatically:

- **Same pointing** — all science frames at one position get a single
  ``comb_id`` and coadd into one spec1d/spec2d.
- **Sampling dithers** — small offsets to fill in the lenslet sampling: each
  distinct position gets its own ``comb_id`` and reduces to its own
  spec1d/spec2d.
- **Large sky offsets** — an offset far from the target (e.g. to acquire sky
  for an extended source that would contaminate the sky fibers) lands in its
  own cluster and is reduced separately, just like any other position.

Two informational columns are written to the ``.pypeit`` file to make the
grouping transparent:

- ``dithoff`` — offset in arcsec from the setup's reference pointing (the
  earliest-MJD science/standard frame).
- ``dithpos`` — the group's ``P01``/``P02``/... label.

.. note::

   Automatic assignment is skipped entirely if you pre-set any ``comb_id`` in
   the ``.pypeit`` file, so a hand-tuned grouping is always honored.  To
   override the automatic result, edit the ``comb_id`` column (and, if
   pairing frames, ``bkg_id``) directly.  Note that the Binospec IFU takes its
   sky from the dedicated sky fibers via a joint fit rather than from a nod
   partner, so ``bkg_id`` is left unset by the automatic assignment.

Fiber throughput correction and sky subtraction
++++++++++++++++++++++++++++++++++++++++++++++++

Fiber-to-fiber throughput is corrected with a single scalar per fiber
rather than a wavelength-dependent flat division.  The wavelength-dependent
spectral response (lamp × system) is *not* removed here; it is left for
flux calibration downstream.  The reduction proceeds as follows:

1. The ``FiberFlatImages`` calibration is loaded and each fiber's flat
   spectrum is collapsed to a single ``fiber_throughput`` scalar — the
   median over the central wavelength region, divided by the typical
   science-fiber median so science fibers sit near unity and sky fibers
   scale up by their larger on-sky footprint.  The full extracted flat
   spectra (``normflat``) are retained for diagnostics only.

2. When the spectrograph supplies a static ``fiber_illumination.fits``
   vector (Binospec does), it is multiplied into the per-fiber scalar as
   a refinement of the flat-derived throughput.  The IDL pipeline's
   side-B (``DET02``) calibrations are stored in a frame that is
   spatially mirrored relative to PypeIt's DET02 image, so the side-B
   reference fiber profile is mirrored onto the PypeIt frame when it is
   loaded, and this vector is reversed to match its row order.

3. The combined scalar is attached to each fiber's ``SpecObj`` so that
   the sky-model fit and the post-extraction correction apply the same
   value.

Sky subtraction uses a single 2D B-spline rather than a per-fiber 1D
model.  Every fiber is boxcar pre-extracted from the un-subtracted image,
using the same aperture as its final extraction, the aperture sums are divided by each fiber's throughput scalar onto a
common surface, and one B-spline in ``(wavelength, normalized spatial
position)`` is fit — by default jointly over the sky *and* science fibers
(see `Tuning the joint sky fit`_).  Each fiber's predicted sky spectrum is
scaled back to detector counts and distributed across the fiber aperture
using the empirical spatial profile from the flat, producing a genuine
per-pixel 2D ``SKYMODEL``.  Standard extraction then runs on
``sciimg - skymodel``, after which the per-fiber throughput scalar is
divided out of the extracted ``BOX`` and ``OPT`` spectra.

To suppress dipole residuals on bright OH lines, the B-spline fit is run
in two passes: after the first pass each fiber's wavelength solution is
shifted by the small offset that best matches the joint model, and the
fit is repeated.

The IDL pipeline additionally matches the (typically wider) science-fiber
line-spread function by broadening the sky model per fiber.  This LSF
matching step is not currently applied by PypeIt.

Tuning the joint sky fit
++++++++++++++++++++++++

The Binospec IFU sky model is a single 2D B-spline.  By default it is fit
jointly to the dedicated sky fibers *and* all science fibers, relying on
the standard iterative sigma rejection to down-weight pixels that contain
real source flux.  Pulling the science fibers into the fit gives it many
more samples per wavelength and generally produces a smoother, better
constrained sky model.  Two parameters in the ``[reduce][skysub]`` block
control which fibers contribute:

``joint_fit_use_sci`` (:obj:`bool`, default ``True``)
   When ``True``, the global sky B-spline is fit jointly to the dedicated
   sky fibers and the science fibers.  When ``False``, only the dedicated
   sky fibers (those whose ``MASKDEF_OBJNAME`` starts with ``SKY``) are
   used — the legacy behaviour.  Set this to ``False`` when most science
   fibers carry significant source flux (e.g. a target that fills much of
   the field), so that source light cannot leak into the sky model.

``sci_exclude_radius`` (:obj:`float`, default ``None``, in arcsec)
   When set *and* ``joint_fit_use_sci = True``, any science fiber whose
   on-sky position lies within this radius of the IFU geometric center is
   dropped from the fit.  This is the middle ground between the two
   ``joint_fit_use_sci`` extremes: use this to exclude inner science
   fibers most likely to contain source flux while retaining fibers away
   from the source for additional sky background information.  The default
   (``None``) keeps all science fibers.

To disable the joint fit and use only the dedicated sky fibers, add the
following to your ``.pypeit`` file:

.. code-block:: ini

    [reduce]
        [[skysub]]
            joint_fit_use_sci = False

To keep the joint fit but exclude science fibers within 3 arcsec of the
field center (e.g. for a bright extended target):

.. code-block:: ini

    [reduce]
        [[skysub]]
            joint_fit_use_sci = True
            sci_exclude_radius = 3.0

.. _mmt_binospec_ifu_coordinates:

Position angle and fiber coordinates
++++++++++++++++++++++++++++++++++++

The primary headers of the spec1d and spec2d files, and the ``FLUX`` and
``VAR`` extension headers of the datacube files, include the position angle of
the observation, ``POSANG`` (in degrees), read from the raw frames.

In the IFU spec1d files, the ``RA`` and ``DEC`` of each science fiber (in
decimal degrees) give its position on the sky, and ``MASKDEF_ID`` and
``MASKDEF_OBJNAME`` give its fiber ID and name.  The positions are computed
from the offset of the fiber from the center of the IFU, rotated by
``POSANG``, about the sky coordinates of the center of the IFU.  The catalog
coordinates of the observation (``RA`` and ``DEC`` in the primary header) do
not fall on the center of the IFU, but 0.95 arcsec from it in +x and 0.38
arcsec in +y (see below for the orientation).  This offset was measured with
standard stars observed between 2023 December and 2026 June, is the same at all
position angles, and is included in the fiber coordinates and in the WCS of the
datacubes, which use the same projection.  The sky fibers are
outside the science field, so their ``RA`` and ``DEC`` are not set.  For
example, to list the fibers within 1 arcsec of a position:

.. code-block:: python

   import numpy as np
   from astropy.coordinates import SkyCoord
   from pypeit.specobjs import SpecObjs

   sobjs = SpecObjs.from_fitsfile('spec1d_obj.fits')
   sci = sobjs[np.array([s.RA is not None for s in sobjs])]
   fibers = SkyCoord(sci.RA.astype(float), sci.DEC.astype(float), unit='deg')
   target = SkyCoord('12h36m11.9s', '+62d16m34s')
   print(sci.NAME[fibers.separation(target).arcsec < 1.])

For ``POSANG = 0``, +y is north and +x is west in the instrument frame; for
other position angles, the field is rotated by ``POSANG`` from north through
east.  The absolute accuracy of the coordinates is set by the accuracy of the
pointing, which varies by about 0.2 arcsec (rms) along each axis, and of the
catalog coordinates in the raw header.  The right ascension is often rounded to
0.1 s of time, i.e., by up to 0.75 arcsec, and proper motion is not applied.

.. note::

   Adjacent fibers are 0.6 arcsec apart, so matching spectra by ``RA`` and
   ``DEC`` with :ref:`pypeit_collate_1d` groups neighboring fibers together
   unless the ``tolerance`` is well below 0.6 arcsec.

.. warning::

   IFU data reduced with PypeIt 3.0 or earlier should be re-reduced:

   - The spatial scale of the fiber positions was 3 times too large, so the
     dimensions and WCS of the datacubes, and the coordinates used by
     ``pypeit_binospec_ifu_extract``, are incorrect.  The scale also affected
     which fibers were excluded from the sky model by ``sci_exclude_radius``;
     divide any value that was adjusted to the previous scale by 3.
   - The spec1d files do not include ``POSANG`` or the fiber coordinates.
     Rebuilding the datacubes from these files corrects the scale, but not the
     rotation to the position angle; a warning is issued.

Producing datacubes
+++++++++++++++++++

Because the Binospec IFU is fiber-fed rather than slicer-based, the
general-purpose ``pypeit_coadd_datacube`` script (designed for slicer
IFUs like KCWI) does not produce correct results.  Instead, use the
dedicated ``pypeit_binospec_ifu_cube`` script that reads
extracted 1D fiber spectra from spec1d files and
builds a datacube.

By default, optimal (``OPT``) extraction columns are used; pass
``--boxcar`` to use boxcar (``BOX``) extraction columns instead.  Sky
subtraction is already applied by the pipeline, so no additional sky
subtraction is performed.

The script then:

1. Identifies sky vs. science fibers from fiber metadata
2. Resamples all fiber spectra onto a common linear wavelength grid
3. Combines both detectors (up to 640 science fibers total)
4. Maps each fiber to its on-sky position using the IFU layout
   calibration file (``bino_IFU_sky_layout.fits``)
5. Interpolates the irregularly-spaced fiber positions onto a regular
   spatial grid using ``scipy.interpolate.griddata``

.. note::

   Each fiber is matched to its layout entry by fiber name (e.g.,
   ``B122``), using the names assigned during fiber identification.  Dead
   fibers (B27, B79, B159, and B199 on side B) have no spectrum and are
   omitted.

.. note::

   Fiber-to-fiber throughput correction is handled entirely by the
   pipeline (the per-fiber throughput scalar, optionally refined by the
   static fiber illumination vector, divided out of the extracted
   spectra).  No additional illumination correction is needed before
   building datacubes.  Spectral response (flux calibration) from
   standard star observations is not yet implemented.

Basic usage
^^^^^^^^^^^

To build datacubes from spec1d files:

.. code-block:: bash

   pypeit_binospec_ifu_cube spec1d_*.fits

Each input file produces a separate output datacube named
``cube_sci_img_*.fits``.  Each cube combines both detectors and
contains ``FLUX`` and ``VAR`` extensions.

Command-line options
^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

   pypeit_binospec_ifu_cube spec1d_*.fits [options]

``--output FILENAME``
   Output FITS filename.  Only valid when processing a single input
   file.  Default is auto-generated from the input filename
   (e.g., ``cube_sci_img_*.fits``).

``--spatial_scale SCALE``
   Output spatial pixel scale in arcsec.  Default is 0.27, which
   matches the IDL pipeline (``scl = 0.269461``).

``--boxcar``
   Use boxcar (``BOX``) extraction columns from the spec1d file
   instead of the default optimal (``OPT``) columns.

``--method METHOD``
   Spatial interpolation method: ``nearest``, ``linear`` (default), or
   ``cubic``.  The ``linear`` method is recommended for most use cases.

Output format
^^^^^^^^^^^^^

The output FITS file contains:

- **Extension 0** (``PRIMARY``): Empty primary HDU
- **Extension 1** (``FLUX``): 3D datacube with axes
  (NAXIS1=RA, NAXIS2=DEC, NAXIS3=wavelength) and a full 3-axis WCS
  (``RA---TAN``, ``DEC--TAN``, ``WAVE``)
- **Extension 2** (``VAR``): Variance datacube with the same shape and
  WCS

The cube can be viewed directly with tools like ds9 or QFitsView.
Typical output dimensions for the default spatial scale are approximately
63 x 47 spatial pixels, with the number of wavelength pixels depending
on the grating and wavelength coverage.

.. note::

   The datacube construction can be sped up significantly by using an
   accelerated BLAS library.  On macOS (13.3+), switching to Apple's
   ``newaccelerate`` backend yielded a ~3x speedup.  See the
   `conda-forge BLAS documentation
   <https://conda-forge.org/docs/maintainer/knowledge_base/#switching-blas-implementation>`__
   for instructions on selecting a BLAS implementation with conda, e.g.:

   .. code-block:: bash

      conda install "libblas=*=*newaccelerate"

Interactive 1D fiber extraction
++++++++++++++++++++++++++++++++

The ``pypeit_binospec_ifu_extract`` script opens an interactive matplotlib
GUI showing the IFU as a hexagonal grid of fibers, colored by per-fiber
integrated flux.  Users select fibers via rectangle, circle, or
individual-click modes and write the combined extracted 1D spectrum as a
:class:`~pypeit.onespec.OneSpec` FITS file readable by
``pypeit_show_1dspec``, ``pypeit_coadd_1dspec``, and other 1D-spectrum
tools.

Basic usage
^^^^^^^^^^^

.. code-block:: bash

   pypeit_binospec_ifu_extract spec1d_obj.fits

By default the script uses optimal (``OPT_*``) extraction columns; pass
``--boxcar`` to use boxcar (``BOX_*``) instead.  The output filename
defaults to the input basename with ``spec1d_`` replaced by
``extract1d_`` (e.g. ``spec1d_obj.fits`` → ``extract1d_obj.fits``).  The fibers
are placed on the sky using their ``RA`` and ``DEC`` in the spec1d file (see
:ref:`mmt_binospec_ifu_coordinates`).

Command-line options
^^^^^^^^^^^^^^^^^^^^

``-o, --output FILENAME``
   Output OneSpec FITS filename.  Default is auto-generated from the
   input filename.

``--boxcar``
   Use boxcar (``BOX_*``) extraction columns from the spec1d file
   instead of the default optimal (``OPT_*``) columns.

GUI controls
^^^^^^^^^^^^

- **Rectangle / Circle**: drag in the fiber view to select a spatial
  region.  Selected fibers are highlighted in cyan as you drag.
- **Click Fibers**: click individual hexagons to toggle them in or out
  of the selection.  Combine with rectangle/circle selections — both
  contribute to the final extraction.
- **Wavelength slider**: restrict the per-fiber integrated flux used to
  colour the hex grid.
- **Extract Spectrum**: resample all selected fibers onto a common
  wavelength grid and sum, propagating inverse variance.
- **Reset Display**: clear the selection and restore the full-range
  wavelength view.
- **Save Spectrum**: write the extracted spectrum to the output OneSpec
  FITS file.

Sky-line masking
^^^^^^^^^^^^^^^^

Per-fiber integrated flux used to colour the hex grid masks out the
brightest optical sky lines (5577 Å, Na I D 5890/5896 Å, [OI]
6300/6363 Å, plus the OH band centers around 7340–8867 Å) within
±10 Å.  This prevents residual sky-subtraction artifacts from biasing
the visualization.  The masking applies *only* to the hex display:
extracted spectra are summed over the full wavelength range.
