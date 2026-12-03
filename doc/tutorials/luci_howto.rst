.. _lbt_luci2_tutorial:

==============
LBT/LUCI HOWTO
==============

This tutorial guides the user through the reduction of near-infrared (NIR) long-slit spectroscopic data from **LBT/LUCI2** (``lbt_luci2``), using the ``luci2_G210K`` dataset from the :ref: `PypeIt Development Suite repository <dev-suite>`.

This dataset contains four 150-second exposures of the science target, NGC1289, and 2 60-sec (6x 10-sec integrations) of the A0V telluric standard, HIP13917.
Between the exposures, the telescope was dithered along the slit in a "fuzzy" ABBA pattern, in which there is a small, random, jitter about the A and B positions.
The instrument was configured with the high resolution G210 grating, the K filter, the 1.00 arcsecond longslit and the N1.8 Camera.

Setup
=====


Organize Your Data and Environment
----------------------------------

Download the ``lbt_luci/luci2_G210K`` folder from the ``RAW_DATA`` directory of the :ref:`Pypeit-development-suite github <https://github.com/pypeit/PypeIt-development-suite/tree/main/pypeit_files>`_ Google Drive (or access it locally if you have Google Drive mounted).
This directory contains raw datafiles. Ideally they should be corrected for crosstalk, as described on the :ref:`LBTO SciOps webpages under LUCI -> Detector <https://scienceops.lbto.org/luci/instrument-characteristics/detector/>`. The non-linearity correction will be applied in pypeit.

Create a separate directory, e.g. pypeit_rdx/ in which to run pypeit. 

   .. code-block:: bash

 mkdir -p ~/pypeit_luci2_tutorial/pypeit_rdx/
 cd ~/pypeit_luci2_tutorial/pypeit_rdx/

Run pypeit_setup
----------------

Before generating configuration files, check the FITS headers and frame types using :ref:`pypeit_setup`:

   .. code-block:: bash

 pypeit_setup -r /path/to/RAW_DATA/lbt_luci/luci2_G210K -s lbt_luci2

   This dataset contains:

   * **Science & Sky/Arc frames** (``luci2.20180103.0072.fits`` – ``0075.fits``): Four 150 s exposures of ``NGC1289``. Because K-band night-sky OH emission lines on the science frames themselves are used for wavelength calibration and tilt tracing, these frames are typed as ``arc,science,tilt``.
   * **Standard star frames** (``luci2.20180103.0066.fits`` – ``0067.fits``): Two 60 s exposures of ``HIP13917`` typed as ``standard``.
   * **Lamp-off and Lamp-on flats** (``luci2.20180103.0162.fits`` – ``0171.fits``): Five 11 s ``lampoffflats`` frames and five 11 s ``pixelflat,trace`` frames used to subtract thermal background in the K-band and trace the slit edges.

Generate the ``.pypeit`` Reduction File
---------------------------------------

Run :ref:`pypeit_setup` specifying the ``lbt_luci2`` spectrograph, and the configuration A. This dataset uses only one configuration of the spectrograph, but some datasets might use 2, e.g. the low resolution G200 grating at first and second orders to cover the z+J bands and H+K bands, respectively.

.. code-block:: bash

 pypeit_setup -r /path/to/RAW_DATA/lbt_luci/luci2_G210K -s lbt_luci2 -c A

This creates the directory ``lbt_luci2_A/`` containing ``lbt_luci2_A.pypeit``. 

Review and Edit the ``.pypeit`` File 
------------------------------------

Open ``lbt_luci2_A/lbt_luci2_A.pypeit`` in a text editor and verify that the parameter block, setup block, and data block match the reference configuration in ``PypeIt-development-suite/pypeit_files/lbt_luci_luci2_g210k.pypeit`` (`PypeIt-development-suite repository <https://github.com>`_). See :ref:`pypeit_file` for full syntax details.

Parameter Block
+++++++++++++++

Ensure the following parameters are set at the top of ``lbt_luci2_A.pypeit`` (see :ref:`wave_calib` and :ref:`skysub` for parameter descriptions):

.. code-block:: ini

   # User-defined execution parameters
   [rdx]
       spectrograph = lbt_luci2
   [calibrations]
      [[wavelengths]]
           reid_arxiv = lbt_luci2_G210K_22000.fits
           method = full_template
      [[standardframe]]
           [[[process]]]
           spat_flexure_correct = True
      [[slitedges]]
               minimum_slit_length = 120.0   # both of these parameters are necessary to 
               edge_thresh = 100.0   # reject AFC pinholes and choose only the long-slit.
   [reduce]
      [[skysub]]
           #global_sky_std = True #False is the default
      [[findobj]]
           maxnumber_std = 1
           maxnumber_sci = 1
           skip_final_global = True
   [scienceframe]
      [[process]]
           spat_flexure_correct = True
   [flexure]
          spec_method = boxcar
          spectrum = model

Key configuration details for this dataset:

* ``reid_arxiv = lbt_luci2_G210K_22000.fits`` and ``method = full_template``: Cross-correlates the K-band OH sky lines against the archived LUCI2 G210 2.2 μm template.
* ``minimum_slit_length = 120.0`` and ``edge_thresh = 100.0``: Filters out Active Flexure Compensation (AFC) pinholes on the detector so PypeIt traces only the main ``LS_1.00arcsec`` longslit.
* ``spat_flexure_correct = True``: Corrects for spatial flexure shifts between the flat-field calibrations and the science/standard exposures.
* ``maxnumber_sci = 1`` and ``maxnumber_std = 1``: Restricts object finding to the single primary target in each slit.

Setup and Data Block 
++++++++++++++++++++

Confirm that the setup block and ``data read`` table at the bottom of your ``.pypeit`` file match the frame types (:ref:`frame_types`) and source-background nod pairs (``comb_id`` and ``bkg_id``; see :ref:`a-b_differencing`) shown below (updating ``path`` to point to your local ``RAW_DATA`` directory).
The ''comb_id`` numbers were automatically assigned in ``pypeit_setup``, but the ``bkg_id`` numbers were hand-edited according to the dither pattern used, in this case a nod from position A (+ random jitter, "fuzzy") to position B (+plus random jitter, "fuzzy") was repeated, and the random jitter 
insures that the target does not fall on exactly the same pixel twice. With this pattern, image 4 is a good background for image 3, but image 5 is not - it would be too close (and is also further in time).


.. code-block:: ini

   # Setup
   setup read
   Setup A:
     camera: N1.8 Camera
     decker: LS_1.00arcsec
     dispangle: 2.2000000477
     dispname: G210 HiRes
     filter1: K
   setup end

   # Data block 
   data read
    path /path/to/RAW_DATA/lbt_luci/luci2_G210K
                   filename |        frametype |                 ra |                 dec |              target |   dispname |        decker | binning |          mjd |      airmass | exptime |    dispangle | filter1 |      camera | calib | comb_id | bkg_id |   idname
   luci2.20180103.0072.fits | arc,science,tilt |  49.70759166666666 | -1.9733497222222223 |             NGC1289 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.192495 | 1.2434061856 |   150.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       3 |      4 |   object
   luci2.20180103.0073.fits | arc,science,tilt |  49.70759166666666 | -1.9733497222222223 |             NGC1289 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.194709 | 1.2468196524 |   150.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       4 |      3 |   object
   luci2.20180103.0074.fits | arc,science,tilt |  49.70759166666666 | -1.9733497222222223 |             NGC1289 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.196865 | 1.2509529231 |   150.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       5 |      6 |   object
   luci2.20180103.0075.fits | arc,science,tilt |  49.70759166666666 | -1.9733497222222223 |             NGC1289 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.199137 | 1.2561246976 |   150.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       6 |      5 |   object
   luci2.20180103.0162.fits |     lampoffflats | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.600264 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 | flat_off
   luci2.20180103.0163.fits |     lampoffflats | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.600529 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 | flat_off
   luci2.20180103.0164.fits |     lampoffflats | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.600771 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 | flat_off
   luci2.20180103.0165.fits |     lampoffflats | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.601013 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 | flat_off
   luci2.20180103.0166.fits |     lampoffflats | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.601254 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 | flat_off
   luci2.20180103.0167.fits |  pixelflat,trace | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.601536 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 |     flat
   luci2.20180103.0168.fits |  pixelflat,trace | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.601799 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 |     flat
   luci2.20180103.0169.fits |  pixelflat,trace | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.602044 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 |     flat
   luci2.20180103.0170.fits |  pixelflat,trace | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.602287 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 |     flat
   luci2.20180103.0171.fits |  pixelflat,trace | 189.68053749999999 |  0.9347619444444445 | SDSS J084135+010156 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.602521 |          1.0 |    11.0 | 2.2000000477 |       K | N1.8 Camera |     0 |      -1 |     -1 |     flat
   luci2.20180103.0066.fits |         standard |  44.81989166666666 |            1.244555 |            HIP13917 | G210 HiRes | LS_1.00arcsec |     1,1 |  58121.18176 | 1.2024008179 |    60.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       1 |      2 | standard
   luci2.20180103.0067.fits |         standard |  44.81989166666666 |            1.244555 |            HIP13917 | G210 HiRes | LS_1.00arcsec |     1,1 | 58121.182822 | 1.2042205729 |    60.0 | 2.2000000477 |       K | N1.8 Camera |     0 |       2 |      1 | standard
   data end


Notice how comb_id and bkg_id pair the nodded exposures:
* Standard star (HIP13917): 0066.fits (comb_id = 1, bkg_id = 2) and 0067.fits (comb_id = 2, bkg_id = 1).
* Science target (NGC1289): Pair 1 uses 0072.fits (comb_id = 3, bkg_id = 4) and 0073.fits (comb_id = 4, bkg_id = 3); Pair 2 uses 0074.fits (comb_id = 5, bkg_id = 6) and 0075.fits (comb_id = 6, bkg_id = 5).

Run the Main Reduction
======================

Execute :ref:run_pypeit on your configuration file:

.. code-block:: bash

   cd lbt_luci2_A
   run_pypeit lbt_luci2_A.pypeit

PypeIt will generate master calibrations in Calibrations/, reduced 1D and 2D spectra for both HIP13917 and NGC1289 in Science/, and diagnostic plots in QA/. See :ref:outputs for a complete guide to the output directory structure.

Inspect the QA plots and Outputs
================================

Before proceeding to post-processing, verify the reduction quality (see :ref:qa):

1. Slit Edges & Wave Tilts. Open QA/MF_A.html in a web browser to check that only the single long-slit was traced (confirming that the AFC pinholes were rejected) and that the OH-line wavelength calibration RMS is well below ~0.2 pixels.
2. 2D Sky Subtraction & Object Trace. Inspect the reduced 2D images and trace overlays using :ref:pypeit_show_2dspec:.. code-block:: bashpypeit_show_2dspec Science/spec2d_luci2.20180103.0072-NGC1289_LUCI2_20180103T043711.568.fitsConfirm that the positive object trace is centered in the extraction aperture and that negative A–B nod traces are properly masked out.
3. 1D Extracted Spectra. Inspect the extracted 1D spectrum (OPT optimal extraction and BOX boxcar extraction) using :ref:pypeit_show_1dspec:.. code-block:: bashpypeit_show_1dspec Science/spec1d_luci2.20180103.0072-NGC1289_LUCI2_20180103T043711.568.fits
4. Flux Calibration, Coaddition, and Telluric Correction

Post-processing
===============

Once run_pypeit finishes reducing both HIP13917 and NGC1289, complete the NIR post-processing steps using the :doc:scripts:

Flux-Calibration
----------------

Generate the NIR Sensitivity Function. Run :ref:pypeit_sensfunc with --algorithm IR on one of the reduced HIP13917 standard star frames (see :doc:fluxing):.. code-block:: bashpypeit_sensfunc Science/spec1d_luci2.20180103.0066-HIP13917_*.fits --algorithm IR -o sens_luci2_G210K.fits

Flux-Calibrate the Science Spectra. Generate a fluxing input file via :ref:pypeit_flux_setup (pypeit_flux_setup Science/), add sensfile = sens_luci2_G210K.fits to the configuration block, and apply it to the NGC1289 frames with :ref:pypeit_flux_calib:.. code-block:: bashpypeit_flux_calib flux_calib.flux


Co-add the 1D spectra
---------------------

Coadd the 1D Science Spectra. Combine all four flux-calibrated exposures of NGC1289 (0072–0075) into a single high-S/N 1D spectrum using :ref:pypeit_coadd_1dspec (see :doc:coadd1d):.. code-block:: bashpypeit_coadd_1dspec coadd1d.coadd1d

Correct for Telluric Absorption
-------------------------------

Correct for K-Band Telluric Absorption. Fit and remove atmospheric absorption features using PypeIt’s atmospheric model grids with :ref:pypeit_tellfit (see :doc:telluric):.. code-block:: bashpypeit_tellfit NGC1289_coadd.fits --objmodel poly(Since NGC1289 is a galaxy, a polynomial continuum model --objmodel poly is typically used for telluric fitting.)
