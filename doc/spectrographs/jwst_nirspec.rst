.. include:: ../include/links.rst

.. _jwst_nirspec:

************
JWST NIRSpec
************

Overview
========

This file summarizes the instrument-specific settings and the reduction
workflow for the JWST/NIRSpec spectrograph (PypeIt name ``jwst_nirspec``).

.. _jwst_nirspec_background:

JWST background
---------------

This page assumes some familiarity with NIRSpec and the JWST calibration
pipeline.  For readers new to JWST, relevant background is given in the `JWST User
Documentation <https://jwst-docs.stsci.edu/>`__ (JDox) and the `jwst`_
pipeline documentation.

NIRSpec is a near-infrared (0.6--5.3 micron) spectrograph on the James Webb
Space Telescope. It has two 2048x2048 detectors, NRS1 and NRS2, placed next
to each other along the dispersion direction; depending on the disperser and
on the position of the slit, the spectrum of a slit falls on one detector or
on both.  The light is dispersed by a prism (R ~ 100), used with the CLEAR
filter, or by one of the medium- (R ~ 1000) or high-resolution (R ~ 2700)
gratings, each used with a matching filter.

PypeIt reduces two NIRSpec observing modes: `fixed-slit spectroscopy
<https://jwst-docs.stsci.edu/jwst-near-infrared-spectrograph/nirspec-observing-modes/nirspec-fixed-slits-spectroscopy>`__
(FS), which uses a few slits with fixed names (e.g., ``S200A2``), and
`multi-object spectroscopy
<https://jwst-docs.stsci.edu/jwst-near-infrared-spectrograph/nirspec-observing-modes/nirspec-multi-object-spectroscopy>`__
(MOS), in which the micro-shutter assembly (MSA) opens a few adjacent shutters
on each target to form a numbered *slitlet*.  In both modes, the target is
usually nodded along the slit (e.g., a 3-point nod for FS or a 3-shutter nod
for the MSA), so that the background can be measured in the other exposures.

The detectors are read "up the ramp": each pixel is sampled many times during
an exposure without being reset, and its count rate is the slope of the
resulting ramp.  The raw data are processed by the JWST pipeline in `stages
<https://jwst-docs.stsci.edu/jwst-science-calibration-pipeline/stages-of-jwst-data-processing>`__,
and the output of each step is saved in a file whose name ends with a suffix
identifying the step (see the `file naming convention
<https://jwst-pipeline.readthedocs.io/en/latest/jwst/data_products/file_naming.html>`__):

    - `Stage 1
      <https://jwst-pipeline.readthedocs.io/en/latest/jwst/pipeline/calwebb_detector1.html>`__
      (``calwebb_detector1``) applies the detector-level corrections and fits
      the ramps of the raw files (``_uncal.fits``), producing a count-rate
      image for each exposure and detector (``_rate.fits``).
    - `Stage 2
      <https://jwst-pipeline.readthedocs.io/en/latest/jwst/pipeline/calwebb_spec2.html>`__
      (``calwebb_spec2``) attaches to the count-rate image a model of the
      instrument (the GWCS), which maps each pixel to its wavelength and
      position in the slit (``_assign_wcs.fits``); it then cuts out each slit
      and applies the flat-field, path-loss, bar-shadow, and photometric
      corrections.  The calibrated cutouts of all the slits are saved in the
      ``_cal.fits`` file (one set of extensions per slit, identified by the
      ``SLTNAME`` header keyword), and the flat field of each slit in the
      ``_interpolatedflat.fits`` file.
    - Stage 3 combines the exposures and extracts the 1D spectra; PypeIt does
      not use it, since it performs these steps itself.

The pipeline steps use calibration *reference files* (e.g., flat fields and
the instrument model), selected according to the instrument mode and the date
of the observation from the `JWST Calibration Reference Data System (CRDS)
<https://jwst-pipeline.readthedocs.io/en/latest/jwst/user_documentation/reference_files_crds.html>`__;
a CRDS *context* identifies a consistent set of reference files.

.. _jwst_nirspec_approach:

Reduction with PypeIt
---------------------

PypeIt can reduce NIRSpec fixed-slit (FS, ``EXP_TYPE = NRS_FIXEDSLIT``) and
multi-object (MSA, ``EXP_TYPE = NRS_MSASPEC``) spectroscopy (see
:ref:`jwst_nirspec_tested` for the modes that have been tested so far).
Instead of processing the raw ramps directly,
PypeIt starts from the products of the first two stages of the `jwst`_ pipeline
(``calwebb_detector1`` and ``calwebb_spec2``):

    - the ramp fitting, the detector-level corrections, and the WCS assignment
      are performed by the JWST pipeline;
    - the wavelength calibration, the slit positions, and the flat-field,
      path-loss, bar-shadow, and photometric corrections are taken from the
      JWST calibrated (``_cal.fits``) and interpolated flat-field
      (``_interpolatedflat.fits``) files;
    - PypeIt then performs the sky subtraction (or the nod subtraction), the
      object finding, the optimal extraction, and the 1D and 2D coadding of
      the exposures.

The data are reduced **one slit at a time**: each slit (or MSA slitlet) is
reduced independently, using the cutout of that slit produced by the JWST
pipeline to define the region of the full-frame detector image(s) to reduce.

The workflow is:

    #. :ref:`jwst_nirspec_preprocess`: run the JWST pipeline with
       ``pypeit_preprocess_jwst``.
    #. :ref:`jwst_nirspec_setup`: create the :ref:`pypeit_file` with
       :ref:`pypeit_setup` and select the slits to reduce.
    #. :ref:`jwst_nirspec_run`: reduce the data with :ref:`run-pypeit`.
    #. :ref:`jwst_nirspec_coadd`: coadd the exposures with
       :ref:`pypeit_coadd_2dspec <coadd2d>` and :ref:`pypeit_coadd_1dspec
       <coadd1d>`.

.. _jwst_nirspec_tested:

Tested modes
------------

The following modes are included in the PypeIt development suite and have
been tested:

.. list-table::
   :header-rows: 1
   :widths: 10 18 12 12 12 36

   * - Mode
     - Aperture (``decker``)
     - Disperser
     - Filter
     - Program
     - Notes
   * - FS
     - ``NRS_S200A2_SLIT``
     - G395M
     - F290LP
     - 1967
     - 3-point nod; the S200A2 slit falls on NRS1 only (``DET01``).
   * - MSA
     - ``NRS_FULL_MSA``
     - G395M
     - F290LP
     - 3543
     - 3-shutter nod; the selected slitlet falls on both NRS1 and NRS2
       and is reduced as a mosaic (``MSC01``).
   * - MSA
     - ``NRS_FULL_MSA``
     - PRISM
     - CLEAR
     - 1287
     - 3-shutter nod (two sets of three exposures); the selected slitlets
       fall on NRS1 only (``DET01``).

Other gratings and filters are expected to work in the same way, but they have
not been tested yet.  Please report any problem on the PypeIt `GitHub
<https://github.com/pypeit/PypeIt/issues>`__ issue tracker.

Installation
============

Two additional packages are needed to reduce NIRSpec data:

    - The `jwst`_ pipeline package is required to run
      ``pypeit_preprocess_jwst``.  It is **not** used by any of the other
      PypeIt scripts.

    - The `stdatamodels`_ package is **required** for the PypeIt reduction.
      PypeIt uses its JWST datamodels to read the GWCS of each slit stored in
      the JWST ``_cal.fits`` files, from which the along-slit platescale of
      the slit and the position of the source in the slit are computed (see
      :ref:`jwst_nirspec_platescale`).  If ``stdatamodels`` is not installed,
      the reduction stops with an error.

Both are installed with:

.. code-block:: console

    pip install "pypeit[jwst]"

If you have already preprocessed your data (or you preprocess them in a
separate environment), you only need ``stdatamodels``:

.. code-block:: console

    pip install "pypeit[jwst_reduce]"

See :ref:`optional-dependencies`.

.. _jwst_nirspec_preprocess:

Preprocessing with the JWST pipeline
====================================

The raw, uncalibrated JWST files (``*_uncal.fits``) can be downloaded from the
`MAST archive <https://mast.stsci.edu/>`__.  The ``pypeit_preprocess_jwst``
script runs the JWST ``Detector1Pipeline`` and ``Spec2Pipeline`` on them, with
the parameters needed to produce the files used by PypeIt.  The JWST pipeline
requires the reference files from the `JWST Calibration Reference Data System
(CRDS) <https://jwst-crds.stsci.edu/>`__; the local CRDS cache is set either
with the ``CRDS_PATH`` environment variable or with the ``--crds_path``
option.  For example:

.. code-block:: console

    pypeit_preprocess_jwst raw_data -o jwst_output --crds_path ~/crds_cache

processes all the ``*_uncal.fits`` files in the ``raw_data`` directory and
writes the results to the ``jwst_output`` directory.

The reference files needed are downloaded from the CRDS server to the local
cache, if not already there.  The server is given by the ``CRDS_SERVER_URL``
environment variable or, if it is not set, it is
``https://jwst-crds.stsci.edu``.  With ``--crds_offline``, the server is not
contacted and only the files already in the local cache are used (the cache is
not modified); in this case, the cache must contain all the files needed.  The
CRDS settings provided with the options of ``pypeit_preprocess_jwst`` only
apply to that run.  Avoid running several instances of ``pypeit_preprocess_jwst``
that download files to the same cache at the same time.

The reference files are selected by a CRDS context.  By default, CRDS uses the
context that matches the installed version of the JWST pipeline (unless the
``CRDS_CONTEXT`` environment variable is set).  A different context, for
example the one used to process older data, can be selected for a single run
with ``--crds_context`` (e.g., ``--crds_context jwst_1413.pmap``, or
``--crds_context jwst-latest`` for the most recent operational context); note
that a context that does not match the installed JWST pipeline may lack
reference files needed by some of its steps.  The context used is recorded in
the ``CRDS_CTX`` keyword of the output files.

Use ``--list`` to see the
files that would be processed, and the ``--pid``, ``--obs``, ``--vis``, ``--vg``,
``--s``, ``--a``, and ``--exp`` options to select a subset of the files based on
the JWST file naming convention.

Compared to the default JWST pipeline, ``pypeit_preprocess_jwst``:

    - applies the ``clean_flicker_noise`` step in stage 1;
    - skips the background subtraction, the master background, the 2D
      resampling, and the 1D extraction in stage 2 (these are performed by
      PypeIt);
    - always applies the bar-shadow correction, so that the illumination
      along the MSA slitlets is flat;
    - saves the ``_assign_wcs.fits``, ``_extract_2d.fits``, and
      ``_interpolatedflat.fits`` intermediate products.

The JWST pipeline step parameters set by ``pypeit_preprocess_jwst`` (see
:func:`~pypeit.jwst_preprocess.default_det1_params` and
:func:`~pypeit.jwst_preprocess.default_spec2_params`) are, in the format of the
JSON files written by ``--save_config``:

.. include:: ../include/jwst_preprocess_defaults.rst

The source type used by the ``srctype`` step (which selects, e.g., the
path-loss correction) is ``EXTENDED`` by default, and can be changed with
``--source_type POINT``.  All other parameters of the JWST pipelines can be
changed by providing JSON files with ``--det1_config`` and ``--spec2_config``;
use ``--save_config`` to write the default parameters to JSON files that can be
edited.  The ``_assign_wcs.fits`` and ``_interpolatedflat.fits`` files needed by
PypeIt are always saved, even if a ``--spec2_config`` file sets the
corresponding parameters (``assign_wcs.save_results`` and
``flat_field.save_interpolated_flat``) to false; a warning is issued if the
``assign_wcs`` or ``flat_field`` step is skipped.  The parameters used in each
run are always saved in the output directory.

For each exposure and detector, PypeIt uses three of the files in the output
directory:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - JWST file
     - PypeIt ``frametype``
     - Used for
   * - ``*_assign_wcs.fits``
     - ``science``
     - Full-frame count-rate image to be reduced.
   * - ``*_cal.fits``
     - ``arc,tilt``
     - Slit cutouts, wavelength maps, path-loss and bar-shadow corrections,
       photometric conversion, and slit GWCS.
   * - ``*_interpolatedflat.fits``
     - ``pixelflat,trace``
     - Flat field.

The ``*`` stands for the name of the exposure and detector, following the JWST
`file naming convention
<https://jwst-pipeline.readthedocs.io/en/latest/jwst/data_products/file_naming.html>`__;
e.g., ``jw01967012001_03102_00001_nrs1``: program 01967, observation 012,
visit 001, visit group 03, parallel sequence 1, activity 02, exposure 00001,
detector NRS1.

The full script usage is:

.. include:: ../help/pypeit_preprocess_jwst.rst

.. _jwst_nirspec_setup:

PypeIt File
===========

Run :ref:`pypeit_setup` on the directory with the output of the JWST pipeline:

.. code-block:: console

    pypeit_setup -r jwst_output -s jwst_nirspec -c all

The frame types are assigned based on the suffix of the file names (see the
table above).  The other files in the directory (e.g., ``*_rate.fits`` or
``*_extract_2d.fits``) are not classified and are commented out in the
:ref:`pypeit_file`.  The instrument configurations are defined by the grating
(``dispname``), the filter (``filter1``), the aperture (``decker``, i.e.,
``APERNAME``), and the target (``TARGNAME``, or ``TARGPROP`` if empty).  The
aperture distinguishes the fixed slits (e.g., ``NRS_S200A2_SLIT``) from the MSA
(``NRS_FULL_MSA``), and the target gives the name of the object observed in a
fixed slit, or of the field (or pointing) observed with the MSA.  The target
name does not always identify a single MSA configuration; this is not needed,
because the slits are read from the ``_cal.fits`` files of each exposure.

The NRS1 and NRS2 files of the same exposure are grouped together: they are
assigned to the same calibration group (``calib``), and the science files get
the same ``comb_id``.  A slit that falls on both detectors needs both files of
each exposure; if one is missing, PypeIt stops with an error (see below to
reduce the slits on a single detector).  Each exposure is calibrated using its
own ``_cal.fits`` and ``_interpolatedflat.fits`` files.  Here is an example of
the :ref:`data_block` for an FS observation with a 3-point nod:

.. code-block:: console

    data read
     path /path/to/jwst_output
                                                filename |       frametype | ... |     dithpat | dithpos | dithoff | calib | comb_id | bkg_id
                 jw01967012001_03102_00001_nrs1_cal.fits |        arc,tilt | ... |        None |    None |     0.0 |     1 |      -1 |     -1
                 jw01967012001_03102_00001_nrs2_cal.fits |        arc,tilt | ... |        None |    None |     0.0 |     1 |      -1 |     -1
    jw01967012001_03102_00001_nrs1_interpolatedflat.fits | pixelflat,trace | ... |        None |    None |     0.0 |     1 |      -1 |     -1
    jw01967012001_03102_00001_nrs2_interpolatedflat.fits | pixelflat,trace | ... |        None |    None |     0.0 |     1 |      -1 |     -1
          jw01967012001_03102_00001_nrs1_assign_wcs.fits |         science | ... | 3-POINT-NOD |       1 |  -0.919 |     1 |       1 |     -1
          jw01967012001_03102_00001_nrs2_assign_wcs.fits |         science | ... | 3-POINT-NOD |       1 |  -0.919 |     1 |       1 |     -1
          ...
    data end

The ``dithoff`` column gives the offset of the exposure along the slit (in
arcsec).  It is the negative of the ``YOFFSET`` header keyword (the offset in
the NIRSpec ideal coordinate frame), so that it follows the PypeIt sign
convention.  This value is only used as a fallback by ``pypeit_coadd_2dspec``;
see :ref:`jwst_nirspec_dithoff`.

Selecting the slits
-------------------

By default, PypeIt reduces all the slits found in the ``_cal.fits`` files.
To reduce only some of them, set the ``maskIDs`` parameter in the
:ref:`parameter_block` of the :ref:`pypeit_file`.  The slits can be selected by
slit name (``SLTNAME``, e.g., ``S200A2`` for a fixed slit, or the slitlet
number for the MSA), by source ID (``SOURCEID``), or by source alias
(``SRCALIAS``):

.. code-block:: ini

    [rdx]
        spectrograph = jwst_nirspec
        maskIDs = 20013731, 183348

The detector(s) used for each slit are determined automatically: a slit that
falls only on NRS1 is reduced as ``DET01``, a slit that falls only on NRS2 as
``DET02``, and a slit that falls on both detectors is reduced as a mosaic of
the two (``MSC01``).  To use a single detector, set the ``detnum`` parameter
(e.g., ``detnum = 1``): the slits that fall on that detector, including those
that also fall on the other, are reduced on it alone, and the other slits are
skipped.  The same happens if the PypeIt file lists only the files of one
detector.

Sky and nod subtraction
-----------------------

By default (``bkg_id = -1``), the sky is modeled and subtracted by PypeIt.
For nodded observations, you can instead subtract the other nod positions by
setting the ``comb_id`` and ``bkg_id`` columns (see :ref:`a-b_differencing`).
For example, for an MSA 3-shutter nod:

.. code-block:: console

                                          filename | frametype | ... | dithpos | calib | comb_id | bkg_id
    jw03543001001_07101_00002_nrs1_assign_wcs.fits |   science | ... |       1 |     1 |       1 |    3,5
    jw03543001001_07101_00002_nrs2_assign_wcs.fits |   science | ... |       1 |     1 |       1 |    3,5
    jw03543001001_07101_00003_nrs1_assign_wcs.fits |   science | ... |       2 |     2 |       3 |    1,5
    jw03543001001_07101_00003_nrs2_assign_wcs.fits |   science | ... |       2 |     2 |       3 |    1,5
    jw03543001001_07101_00004_nrs1_assign_wcs.fits |   science | ... |       3 |     3 |       5 |    1,3
    jw03543001001_07101_00004_nrs2_assign_wcs.fits |   science | ... |       3 |     3 |       5 |    1,3

In this case, the global sky subtraction is usually skipped:

.. code-block:: ini

    [reduce]
        [[findobj]]
            skip_skysub = True

.. _jwst_nirspec_run:

Running PypeIt
==============

Run :ref:`run-pypeit` as usual:

.. code-block:: console

    run_pypeit jwst_nirspec_A.pypeit

For each calibration group, PypeIt loops over the selected slits.  The
calibrations of each slit are built from the JWST products of the exposure
(see :class:`~pypeit.calibrations.NIRSpecSlitCalibrations`):

    - the slit cutout (the ``SLTSTRT1``, ``SLTSIZE1``, ``SLTSTRT2``, and
      ``SLTSIZE2`` header keywords of the ``_cal.fits`` file) defines the
      region of the full-frame science image that is reduced;
    - the wavelength calibration and the tilts are derived from the
      ``WAVELENGTH`` extension of the ``_cal.fits`` file;
    - the bad-pixel mask flags the pixels without a valid wavelength (in the
      ``_cal.fits`` file) or flat-field value (in the
      ``_interpolatedflat.fits`` file), and the slit edges are traced on the
      boundary of the pixels not flagged by this mask (the footprint of the
      slit; see :class:`~pypeit.edgetrace.NIRSpecSlitEdgeTraceSet`);
    - the flat field combines the interpolated flat, the path-loss
      (``PATHLOSS_PS`` or ``PATHLOSS_UN``, depending on the source type) and
      bar-shadow (``BARSHADOW``) corrections, and the photometric conversion
      (``PHOTMJSR``) from the ``_cal.fits`` file.  The reduced spectra are
      therefore already flux calibrated, and no sensitivity function is needed
      (see the :ref:`units of the reduced spectra <jwst_nirspec_units>`).

.. _jwst_nirspec_units:

The ``SCI`` extension of a slit in the JWST ``_cal.fits`` file is in the units
given by its ``BUNIT`` header keyword: MJy (flux density per pixel) for point
sources and MJy/sr (surface brightness) for extended sources, depending on the
source type set by the JWST ``srctype`` step (see the ``--source_type`` option
of ``pypeit_preprocess_jwst``).  PypeIt processes all slits in **MJy per
pixel, regardless of the source type**: for point sources, the processed
science image reproduces the ``SCI`` extension of the slit; for extended
sources, it is the ``SCI`` extension multiplied by the solid angle of a pixel
(the ``PIXAR_SR`` keyword).  The reduced 2D spectra (the ``sciimg``,
``skymodel``, and ``objmodel`` arrays of the spec2d files) are therefore in MJy
per pixel, and the inverse variances are in MJy\ :sup:`-2`.

The extracted 1D spectra (the ``OPT_COUNTS`` and ``BOX_COUNTS`` columns of the
spec1d files, and their errors) are the 2D spectra summed over the spatial
pixels of the extraction (for the optimal extraction, the profile-weighted
estimate of this sum), i.e., flux densities in MJy; for extended sources, this
is the flux within the extraction aperture.  Despite their names, the
``_COUNTS`` columns hold these flux densities.  Because the spectra are already
flux calibrated, no sensitivity function is needed: the ``_FLAM`` columns
(and their errors) are filled with the same spectra converted to
:math:`f_\lambda`, in the PypeIt flux units of :math:`10^{-17}\ {\rm erg\
s^{-1}\ cm^{-2}}\ \mathrm{\mathring{A}}^{-1}` (see
:func:`~pypeit.specobj.SpecObj.apply_fnu_calib`).  This conversion is done
automatically by the NIRSpec extraction (see
:func:`~pypeit.extraction.NIRSpecSlitExtract.run`).  The 2D coadds (see
:ref:`jwst_nirspec_coadd`) are also in MJy per pixel, and the ``_FLAM``
columns of the spectra extracted from them are filled in the same way.  The
units of the 2D spectra are recorded in the ``BUNIT`` keyword of the primary
header of the spec2d files (and read by ``pypeit_coadd_2dspec``), and the same
keyword in the primary header of the spec1d files gives the units of the
``_COUNTS`` columns.

.. _jwst_nirspec_noise:

The variance of the science image follows the PypeIt noise model (see
:ref:`image_proc`): the readnoise variance is taken from the ``VAR_RNOISE``
extension, and the shot noise is computed from the image counts.  The
``VAR_POISSON`` extension is not used: the JWST pipeline subtracts the dark
current from the data before fitting the ramps, but adds the average dark
current back to the count rate when computing ``VAR_POISSON``, so this
extension includes the shot noise of a signal that is no longer in the image.
In PypeIt, the shot noise of the dark current is instead part of the excess
readnoise measured on the pixels without signal (see below).  The noise model
needs the number of detected electrons in each pixel: the JWST count rates are in
DN/s and the ramp fit measures them over the ramp time, :math:`t_{\rm ramp} =
(N_{\rm groups}-1)\ t_{\rm group}\ N_{\rm ints}`, which is shorter than the
effective exposure time (``EFFEXPTM``).  The conversion between the image
counts and the electrons, ``EFFEXPTM`` :math:`/ (g\ t_{\rm ramp})`, where
:math:`g` is the detector gain, is therefore included in the count scaling
used by the noise model, together with the flat-field correction.  The image
itself is not changed, so that it remains flux calibrated (see above).

The 1/f (flicker) noise is removed before the PypeIt reduction by the
``clean_flicker_noise`` step of the JWST pipeline, which
``pypeit_preprocess_jwst`` applies in stage 1 (it is skipped by default by the
JWST pipeline).  Any residual 1/f noise in the pixels without signal is
included in the excess detector noise (see below).  The noise model treats each
pixel independently, so the correlation of the residual 1/f noise along the
detector columns is not modeled.

The ``VAR_RNOISE`` extension underestimates the noise of the pixels without
signal, mostly because of the detector noise that accumulates along the ramp
(a random walk that includes the shot noise of the dark current).  For this
reason, the ``empirical_rn`` parameter is set to true by default for the
science frames, and, for each detector, PypeIt measures the excess detector
noise, i.e., the noise of the pixels without signal that is missing from
``VAR_RNOISE``.  Besides the detector noise, it includes the shot noise of any
faint light below the threshold used to select these pixels.  It is added to
the readnoise variance because, like the readnoise, it does not scale with the
signal in the pixel (see
:func:`~pypeit.images.rawimage.NIRSpecRawImage.estimate_readnoise`):

    - If the PypeIt file lists other exposures with the same configuration
      (e.g., the exposures of a nod sequence, used as science and background
      frames), the excess detector noise is measured on the differences of
      consecutive exposures, in the pixels that receive no light in both
      (e.g., between the slits).  Faint fixed structure in these pixels, such
      as the light leaking through the closed MSA shutters, cancels in the
      differences.  The measurement is done once for each group of exposures
      and applied to all of them.

    - Otherwise (e.g., for a single exposure), the excess detector noise is
      measured on the pixels without signal of the science image itself, and
      a warning is issued: this overestimates the noise if these pixels
      contain faint fixed structure.

The excess detector noise used is reported in the log.

Pixels flagged as ``DO_NOT_USE``, ``HOT``, or ``DEAD`` in the ``DQ`` extension
are masked.  The ``DQ`` flags are defined by the JWST pipeline, and are read by
PypeIt with :class:`~pypeit.images.imagebitmask.JWSTDQBitMask`:

.. include:: ../include/jwstdqbitmask_table.rst

The name of the slit is added to all the output files.  For example, for slit
``S200A2`` the calibration files are named ``Slits_A_1_DET01_slitS200A2.fits.gz``,
``Flat_A_1_DET01_slitS200A2.fits``, etc., and the reduced files are named:

.. code-block:: console

    spec2d_jw01967012001_03102_00001-J2255+0251_NIRSPEC_20221028T062125.115_slitS200A2.fits
    spec1d_jw01967012001_03102_00001-J2255+0251_NIRSPEC_20221028T062125.115_slitS200A2.fits

.. _jwst_nirspec_coadd:

Coadding
========

2D coadd
--------

Use :ref:`pypeit_setup_coadd2d` to create a :ref:`coadd2d_file` for each slit,
selecting the spec2d files with ``--slitname``:

.. code-block:: console

    pypeit_setup_coadd2d -f jwst_nirspec_A.pypeit --slitname S200A2

The detector (or mosaic) on which the slit was reduced is read from its spec2d
files and written in the coadd2d file; it can also be set with ``--det``.

and then run :ref:`pypeit_coadd_2dspec <coadd2d>` on it.  The offsets between
the exposures can be measured from the brightest object (``offsets = auto``,
the default), or computed from the dither offsets recorded in the headers:

.. code-block:: ini

    [coadd2d]
        offsets = header

In the latter case, the dither offsets recorded in the headers of the spec2d
files (see :ref:`jwst_nirspec_dithoff`) are converted to pixels using the
platescale of the slit in each exposure (see :ref:`jwst_nirspec_platescale`).

The platescale of the same source can differ between exposures, e.g., when
coadding observations from different visits in which the source falls on a
different MSA slitlet.  The coadded image is built on a spatial grid in pixels
of the first exposure, and the spatial pixel positions of each exposure are
rescaled by the ratio between its platescale and that of the first exposure,
so that the exposures are aligned along the whole slit, not only at the
position of the reference object.  The offsets reported by
``pypeit_coadd_2dspec`` are in pixels of each exposure, and their conversion
to arcsec uses the platescale of that exposure.

.. _jwst_nirspec_dithoff:

Dither offsets
++++++++++++++

The ``YOFFSET`` header keyword (and therefore the ``dithoff`` column of the
:ref:`pypeit_file`) is the offset of the telescope pointing from the
reference point of the aperture (``APERNAME``).  For the fixed slits, this is
the center of the slit.  For the MSA (``APERNAME = NRS_FULL_MSA``), however,
it is a fixed point of the whole MSA, and ``YOFFSET`` includes the pointing of
the visit, which changes for different visits or MSA configurations.  Within a
visit, the differences between the ``YOFFSET`` values of the exposures are
the nod offsets, but the ``YOFFSET`` values of exposures taken in different
visits cannot be compared.

Instead, for each slit and exposure, PypeIt measures the position of the
source along the slit, relative to the center of the slit, using the source
position recorded by the JWST pipeline (``SRCYPOS``) and the slit GWCS in the
``_cal.fits`` file of the same exposure (see
:func:`~pypeit.spectrographs.jwst_nirspec.slit_source_offset_from_gwcs`).  The
negative of this offset is written to the ``DITHOFF`` keyword of the spec2d
and spec1d files, and it is used by ``pypeit_coadd_2dspec`` when ``offsets =
header``.  Because it is measured from the center of the slit in every
exposure, it can be used to coadd exposures taken in different visits, even
if the source fell in different slitlets.  For example, for an MSA source
observed in two visits with a 3-shutter nod, the offsets computed from
``YOFFSET`` differ from the actual ones by one nod step (:math:`\sim`\ 5
pixels) for the exposures of the second visit, while the offsets computed by
PypeIt agree with the actual ones to within a few hundredths of a pixel.

The JWST pipeline records the position of the source only for the slits that
include a planned source.  For the other slits (i.e., the fixed slits other
than the one targeted by the observation, ``FXD_SLIT``, and the MSA background
slitlets), and if the position of the source cannot be computed from the slit
GWCS, PypeIt writes the ``dithoff`` value of the
:ref:`pypeit_file` (i.e., the negative of ``YOFFSET``), which should only be
used to coadd exposures of the same visit.

.. warning::

    The definition of the dither offset of NIRSpec data changed in PypeIt
    version 2.1.0 (both its sign and its reference point).  Spec2d files
    created with previous versions should be recreated before coadding them
    with ``offsets = header``.

1D coadd
--------

The 1D spectra of the individual exposures can be coadded with
:ref:`pypeit_coadd_1dspec <coadd1d>`.  Because the spectra are already flux
calibrated, set ``flux_value = False`` in the :ref:`coadd1d_file`:

.. code-block:: ini

    [coadd1d]
        coaddfile = J2255+0251_1dcoadd.fits
        flux_value = False

Detector parameters
===================

.. _jwst_nirspec_platescale:

Platescale
----------

The platescale of NIRSpec is not uniform.  Along the slit, the nominal value
is 0.105 arcsec/pixel, while in the dispersion direction it is 0.103
arcsec/pixel (`Jakobsen et al. 2022, A&A, 661, A80
<https://ui.adsabs.harvard.edu/abs/2022A%26A...661A..80J>`__).  However, the
actual along-slit platescale varies by a few percent across the field of
view: it is :math:`\sim`\ 0.1053 arcsec/pixel for the fixed slits, and it
ranges from :math:`\sim`\ 0.103 to :math:`\sim`\ 0.108 arcsec/pixel across the
MSA, depending on the quadrant and the shutter row.

PypeIt therefore computes the along-slit platescale of each slit from the slit
GWCS stored in the ``_cal.fits`` files (see
:func:`~pypeit.spectrographs.jwst_nirspec.slit_platescale_from_gwcs`), and uses
it for that slit instead of the nominal value.  For a slit that falls on both
detectors, the average of the values measured on the two detectors is used.
The value is recorded in the detector parameters of the spec2d files and of
the calibration files (e.g., ``Edges``), and is used, e.g., by the object
finding and by ``pypeit_coadd_2dspec`` (see :ref:`jwst_nirspec_coadd`).

.. warning::

    If the slit GWCS cannot be evaluated, PypeIt issues a warning and uses the
    nominal platescale (0.105 arcsec/pixel) for that slit, which can be off by
    up to :math:`\sim`\ 3% for some MSA slitlets.

Detector gap
------------

When a slit falls on both detectors, the NRS1 and NRS2 cutouts are combined
into a single mosaic image, with a gap of 146 pixels along the dispersion
direction between the two detectors.  This is the separation between the full
2048-pixel arrays given by the CRDS focal-plane-assembly (FPA) reference file,
and corresponds to the :math:`\sim`\ 2.8 mm gap between the light-sensitive
pixels quoted by Jakobsen et al. (2022) once the four reference columns on each
side are excluded.
