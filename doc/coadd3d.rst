
.. include:: include/links.rst

.. _coadd3d:

================
Coadd 3D Spectra
================

Overview
========

This document describes how to combine a set of
fully reduced 2D spectra from multiple exposures into
a single 3D datacube for IFU
spectrographs.

This must be done outside of the data reduction pipeline (:ref:`run-pypeit`);
i.e., PypeIt will *not* coadd your spectra as
part of the data reduction process.

.. _pypeit_coadd_datacube:

pypeit_coadd_datacube
=====================

The primary script is called ``pypeit_coadd_datacube``, which takes
an input file to guide the process.

usage
-----

The script usage can be displayed by calling the script with the
``-h`` option:

.. include:: help/pypeit_coadd_datacube.rst

.. _coadd3d_file:

coadd3d file
------------

The ``pypeit_coadd_datacube`` script requires an
input file to guide the process. PypeIt expects this
file to be located in the same directory as the ``.pypeit``
file that was used to reduce the data. By default, this script
will generate a ``Science_cube`` and a ``QA_cube`` directory and
the datacubes, whitelight images, and QA plots and frames to these
directories.

The name of the input file must end with the suffix ``.coadd3d``.
The format of this type of :doc:`input_files`
includes a :ref:`parameter_block` (required)
and a :ref:`data_block` (required).
In the following example for ``keck_kcwi``, the coadd3d file will be
saved as ``BB1245p4238.coadd3d``:

.. code-block:: ini

    # User-defined execution parameters
    [rdx]
        spectrograph = keck_kcwi
        detnum = 1
    [reduce]
        [[cube]]
            combine = True
            alignment_method = phase
            output_filename = BB1245p4238_datacube.fits
            save_whitelight = True

    # Read in the data
    spec2d read
                               filename  |  scale_corr
    Science/spec2d_scienceframe_01.fits  |  Science/spec2d_scalecorr.fits
    Science/spec2d_scienceframe_02.fits  |  Science/spec2d_scalecorr.fits
    spec2d end


The opening block sets parameters for the reduction steps. Note, by default, ``pypeit_coadd_datacube``
will convert all spec2d files into a spec3d file (i.e. individual datacubes for each exposure).
If you want to combine all exposures into a single datacube, you need to set ``combine = True``,
as in the above example, and provide an ``output_filename``. This is very useful if you want to
combine several standard star exposures into a single datacube for flux calibration, for example.

The spec2d block provides a list of :doc:`out_spec2D` files. You can also specify several optional
corrections as part of the spec2d block, including:

* ``scale_corr``: A relative scale correction file that is used to correct the relative
    spectral sensitivity of the datacube. This relative scale correction ensures that the
    relative spectral sensitivity of the datacube is constant across the field of view.
    The spec2d file used for the ``scale_corr`` column should either be a twilight or dome flat
    reduced as a ``science`` frame (see :doc:`spectrographs/keck_kcwi` for a description of what
    you need to do). In order to use this functionality, you should not reduce your science data
    with a spectral illumination correction. In other words, in your :doc:`pypeit_file` file, set
    the following when you execute :ref:`run-pypeit`:

    .. code-block:: ini

        [scienceframe]
            [[process]]
                use_specillum = False

    You can also use the keywords ``none`` (do not correct this frame), ``image`` (use the relative
    scaling of the science frame), or ``default`` (use the value set in the ``[[cube]]`` block).

* ``grating_corr``: A grating correction file that is used to correct the grating relative sensitivity
    of individual spec2d files. It is unlikely that you will require this correction. This is only required
    if you are combining spec2d files that have very slightly different wavelength solutions *and* you only
    have a sensitivity function for one of these setups. Otherwise, if you have a sensitivity function for
    each setup, you should use the ``sensfile`` option to specify the sensitivity function for each wavelength
    setup. For further details, see :ref:`coadd3d_gratcorr`.
* ``skysub_frame``: A sky subtraction frame that is used to remove the sky background of the datacube.
    For further details, see :ref:`coadd3d_skysub`.
* ``ra_offset``: A right ascension offset that is used to correct the pointing of the datacube.
    For further details, see :ref:`coadd3d_offsets`.
* ``dec_offset``: A declination offset that is used to correct the pointing of the datacube.
    For further details, see :ref:`coadd3d_offsets`.
* ``sensfile``: A sensitivity function file that is used to correct the absolute sensitivity of the datacube.
    The required input file is the sensitivity function, which is generated with the ``pypeit_sensfunc`` script.
    For further details, see :ref:`coadd3d_fluxing`.

.. _pypeit_setup_datacube:

pypeit_setup_datacube
---------------------

The ``pypeit_setup_datacube`` script can be used to create the ``.coadd3d`` file used by
``pypeit_coadd_datacube`` and the ``.extract`` file used by ``pypeit_extract_datacube``.
The script reads a PypeIt file, finds the reduced ``spec2d`` files that already exist in the
associated ``Science`` directory for the requested target, and writes the setup files to
``sources/<target>/`` next to the PypeIt file.  For example:

.. code-block:: console

    pypeit_setup_datacube kcrm_jun10_hizqso.pypeit J0750+6927

By default, no sensitivity function is included in the generated ``.coadd3d`` file, so
``pypeit_coadd_datacube`` will produce an unfluxed cube in counts/s/Angstrom/arcsec^2.
To flux calibrate the datacube, provide a sensitivity function using ``--sensfile``:

.. code-block:: console

    pypeit_setup_datacube kcrm_jun10_hizqso.pypeit J0750+6927 \
        --sensfile /Users/joe/kcrm_observing_2024/dec2024/hiz_qso_dec2024/sens_gd71_000.fits

The white-light wavelength range defaults to ``None,None``.  This means PypeIt will use the
default cube range, which is the common wavelength overlap of the spaxels used to build the
cube.  To set the range explicitly, use either ``--whitelight_range`` or ``--wl_range``:

.. code-block:: console

    pypeit_setup_datacube kcrm_jun10_hizqso.pypeit J0750+6927 \
        --wl_range 9400,10000

To manually set the extraction position, pass the white-light image coordinates to
``--manual`` in ``x:y`` format:

.. code-block:: console

    pypeit_setup_datacube kcrm_jun10_hizqso.pypeit J0750+6927 \
        --manual 9.8:13.6 -o

Here ``x=9.8`` and ``y=13.6`` are the coordinates read from Ginga or DS9 when viewing the
white-light image.  In numpy terms, if the image has shape ``(ny, nx)``, the position
``(x, y)`` refers to ``image[y, x]``; ``x`` indexes the second array axis and ``y`` indexes
the first.  The ``-o``/``--overwrite`` option is needed if the ``.extract`` file already exists
and you want the script to replace it.  The generated ``.extract`` file will include:

.. code-block:: ini

    [reduce]
        [[cube]]
         [[[extraction]]]
           opt_prof_method = user_gauss
           manual = 9.8:13.6

If you reduce additional exposures later, ``--append`` can be used to append any newly
available ``spec2d`` files to the existing ``.coadd3d`` file without changing the existing
``.extract`` file.

run
---

Then run the script:

.. code-block:: console

    pypeit_coadd_datacube BB1245p4238.coadd3d -o

There are several recommended steps of the coadd3d process that can be run separately. These are:

#. Step 1 - Create a datacube of your standard star exposures. It is worthwhile noting that the
    standard star exposures should be reduced with the same setup as the science exposures. The
    datacube is then used to flux calibrate the science exposures.
    The datacube is created by running the following command:

    .. code-block:: console

        pypeit_coadd_datacube StandardStarName.coadd3d -o

#. Step 2 - Extract the 1D spectra from the datacube. This is done by running the following command,
    assuming that the output datacube from the previous step was called ``StandardStarName.fits``.
    The ``pypeit_extract_datacube`` script will produce an output file called
    ``spec1d_StandardStarName.fits``:

    .. code-block:: console

        pypeit_extract_datacube StandardStarName.fits -o

    This script is only designed for point sources. Both a boxcar and an optimal extraction are calculated.
    The boxcar extraction uses a circular aperture with a radius set by the ``boxcar_radius`` parameter.
    The optimal extraction uses the white light image as the object profile. Also note that the extraction
    if performed on the sky-subtracted datacube. Therefore, the ``spec1d`` file contains the 1D spectra
    including a ``BOX_COUNTS_SKY`` and ``OPT_COUNTS_SKY`` columns. These columns do not contain the sky
    counts, but rather the residual level of the sky aperture. This is useful for checking the quality of
    the sky subtraction.

    Manual datacube extraction positions are specified as ``x:y`` image coordinates, matching the values
    read from Ginga or DS9 when viewing the white-light image. In numpy terms, if the white-light image
    has shape ``(ny, nx)``, a position ``(x, y)`` refers to ``image[y, x]``; ``x`` indexes the second
    array axis and ``y`` indexes the first.

#. Step 3 - Generate a sensitivity function from the 1D spectra. This is done by running the following
    command, assuming that the output 1D spectra from the previous step was called
    ``spec1d_StandardStarName.fits``. The ``pypeit_sensfunc`` script will produce an output file called
    ``sens_StandardStarName.fits``:

    .. code-block:: console

        pypeit_sensfunc spec1d_StandardStarName.fits -o sens_StandardStarName.fits

    By default, the sensitivity function is made from the boxcar spectrum of the standard star, so the
    aperture used in the previous step should contain all of its light; see :ref:`coadd3d_fluxing`.
    For further details, see :ref:`sensitivity_function`.

#. Step 4 - Generate a datacube of the science exposures. This is done by running the following command:

    .. code-block:: console

        pypeit_coadd_datacube ScienceName.coadd3d -o

    Note that you will need to specify the sensitivity function file using the ``sensfile`` option in the
    :ref:`coadd3d_file` file. For further details, see :ref:`coadd3d_fluxing`.

.. _coadd3d_warnings:

Check the warnings
==================

After the datacubes are made, ``pypeit_coadd_datacube`` checks them and prints a list of
warnings. The last message is the total number of warnings, including those that were printed
while the datacubes were being made. **Please read all of them**, to make sure that the
datacubes are prepared as you intend. All messages are also in the log file, whose name is given
in the last message. For example:

.. code-block:: console

    [WARNING] - (1/2) Only 3400.6-9398.7 Angstrom can be flux calibrated with the sensitivity
    function sens_STD.fits, but the datacube covers 3000.0-9781.5 Angstrom. The other voxels
    (12% of the wavelength range) are MASKED.

The list includes a warning if:

- the RA, Dec, or wavelength range of the datacube (see the ``ra_min``, ``ra_max``, ``dec_min``,
  ``dec_max``, ``wave_min`` and ``wave_max`` parameters in :ref:`cubepar`, or
  the ``reference_image``) is larger than the range of the data, or if some of the field of view
  is not in the datacube;

- the sensitivity function does not cover the full wavelength range of the datacube (see
  :ref:`coadd3d_fluxing`);

- the datacube extends far beyond the arc lines used for the wavelength solution, i.e., by more
  than 20% of the wavelength range of these lines. The wavelengths are extrapolated there. Voxels
  that are masked because they cannot be flux calibrated are ignored.

A spectrograph can have additional checks. For GTC/MAAT, you are told whether the second-order
light is accounted for, and how to subtract it; see :ref:`gtc_maat_second_order`. Developers can add checks in the
``warnings_coadd_datacube`` method of the spectrograph class.

Combination options
===================

PypeIt currently supports two different methods to convert a spec2d frame into a datacube;
these options are called ``subpixel`` (default) and ``NGP`` (which is short for, nearest grid point),
and can be set using the following keyword arguments:

.. code-block:: ini

    [reduce]
        [[cube]]
            method = ngp

The default option is called ``subpixel``, which divides each pixel in the spec2d frame
into many subpixels, and assigns each subpixel to a voxel of the datacube. Flux is conserved,
but voxels are correlated, and the error spectrum does not account for covariance between
adjacent voxels. The subpixellation scale can be separately set in the spatial and spectral
direction on the 2D detector. If you would like to change the subpixellation factors from
the default values (5), you can optionally set (one or all of) the ``spec_subpixel``,
``spat_subpixel``, and ``slice_subpixel`` parameters as follows:

.. code-block:: ini

    [reduce]
        [[cube]]
            method = subpixel
            spec_subpixel = 3
            spat_subpixel = 7
            slice_subpixel = 10

The total number of subpixels generated for each detector pixel on the spec2d frame is
spec_subpixel x spat_subpixel x slice_subpixel. The default values (5) divide each spec2d pixel
into 5x5x5=125 subpixels during datacube creation.
``spec_subpixel`` is the number of subpixels in the spectral
direction (i.e. predominantly detector columns),
``spat_subpixel`` is the number of subpixels in the
spatial direction (i.e. the long axis of each slice; predominantly along detector rows), and
``slice_subpixel`` is the number of times to divide each of the
slices (i.e. the short axis of each slice). Note that all three of these ``subpixel``
definitions are perpendicular to each other in the datacube.

While the ``spec_subpixel`` and ``spat_subpixel`` options are somewhat intuitive (i.e. the code is
dividing detector columns and rows into smaller subpixels), the ``slice_subpixel`` option may not be
immediately obvious, so consider the following example. Imagine the long edge of the slice aligned
East-West. The short edge of a single slice will span a Dec difference of 0.35 arcseconds in the case
of the Keck/KCWI Small slicer. ``slice_subpixel`` is effectively dividing this slice width further.
If ``slice_subpixel=7`` then this is creating seven subslices, each of width 0.05 arcseconds. The
importance of this becomes really noticeable when combined with the differential atmospheric
refraction (DAR) correction. Consider two wavelengths that have a relative DAR of 0.15 arcseconds.
In this case, choosing a value of ``slice_subpixel=1`` would shift the relative spatial positions by
0.35 arcseconds (i.e. the difference between adjacent slices) compared to the true difference of 0.15
arcseconds. ``slice_subpixel`` divides the flux of the slice into evenly spaced rectangular bins, and
places each of these into a voxel of the final datacube. In the case of a 0.15 arcsecond shift, this
would mean that :math:`3/7` of the flux ends up in one output slice and the remaining :math:`4/7` of
the flux ends up in the adjacent slice.

As an alternative to the ``subpixel`` method, you can convert the spec2d frames into a datacube
with the ``NGP`` method. This algorithm is effectively a 3D histogram. This approach is faster
than ``subpixel``, flux is conserved, and voxels are not correlated. However, this option suffers
the same downsides as any histogram; the choice of bin sizes can change how the datacube appears.
This algorithm takes each pixel on the spec2d frame and puts the flux of this pixel into one voxel
in the datacube. Depending on the binning used, some voxels may be empty (zero flux) while a
neighbouring voxel might contain the flux from two spec2d pixels.

.. _coadd3d_native:

Datacubes at the native sampling
================================

Set ``save_native = True`` to write one datacube for each spec2d frame, at the
native sampling of the instrument:

.. code-block:: ini

    [reduce]
        [[cube]]
            save_native = True

These datacubes contain the data of the spec2d frames (after the sky subtraction
and the flux calibration), rearranged into a cube without further spatial
processing.  Each column is one slice, and each row is one pixel along the
slices.  In particular:

- The axes are those of the instrument, so North is usually not up.  The WCS
  contains the rotation and the pixel scales, which can be different along the
  two axes.
- The differential atmospheric refraction is not corrected, because this would
  move light between slices.  A source therefore moves with wavelength.  To
  extract the spectrum of a point source, it is better to use a datacube that is
  corrected (``combine = True`` or ``save_separate = True``).
- If the frames are aligned (see :ref:`coadd3d_offsets`), the offset of each
  frame is applied to the WCS of its datacube, not to the data.

.. _coadd3d_fluxing:

Flux calibration
================

If you would like to flux calibrate your datacube, you need to
produce your standard star datacube first. Then extract the spectrum
of the standard star using the ``pypeit_extract_datacube`` script. This
will produce a ``spec1d`` file that you will need to use to generate a
sensitivity function in the usual way (see :ref:`sensitivity_function`).
Then, when generating the datacube of the science frame you must include
the name of the sensitivity function in your ``coadd3d`` file as follows:

.. code-block:: ini

    [reduce]
        [[cube]]
            sensfile = my_sensfunc.fits

For all ``SlicerIFU`` spectrographs, the sensitivity function is made from the boxcar
spectrum of the standard star by default. The optimal extraction uses a Gaussian profile,
which misses the light in the wings of the star, and the fluxes of the science datacube
would be too high by the same factor. Make sure that the boxcar aperture contains all of the
light of the standard star. Its radius (in arcseconds) can be set in the ``.extract`` file, or
with the ``--boxcar_radius`` option of ``pypeit_extract_datacube``; by default, it is 4 times
the standard deviation of a Gaussian fit to the star. To use the optimal extraction instead,
call ``pypeit_sensfunc`` with ``--extr OPT``.

The sensitivity function can cover a smaller wavelength range than the data. For example, for
some gratings, PypeIt does not use the part of the standard star spectrum that can be
contaminated by second-order light. The range can be extended by extrapolation, with
``extrap_blu`` and ``extrap_red`` (see :ref:`sensfuncpar`). Outside this range, the data
cannot be flux calibrated. If ``extrap_sens = True`` in the ``[fluxcalib]`` block (the default
for GTC/MAAT), all voxels outside this range are masked in the datacube (the ``BPM`` extension
is 1, and the flux is 0), and a warning gives the wavelength range that can be calibrated (see
:ref:`coadd3d_warnings`). If ``extrap_sens = False``, an error is raised instead. For GTC/MAAT,
see also :ref:`gtc_maat_second_order`.

The flux calibration also corrects each science frame for atmospheric extinction
(see :ref:`extinction_correction`). The correction depends on the algorithm of the
sensitivity function:

- ``UVIS``: the standard star is corrected for extinction when the sensitivity
  function is generated, so the science frames are corrected at their full airmass.

- ``IR``: the standard star is not corrected, so the sensitivity function includes the
  extinction at the airmass of the standard star. The science frames are therefore
  corrected only for the difference between their airmass and that of the standard star.

A datacube of a standard star that is made without a sensitivity function is not
corrected for extinction.

Also, an important note for users that wish to combine multiple standard star exposures
into a single datacube: the sensitivity function uses the airmass of the first standard
star exposure listed in the ``coadd3d`` file. The standard star exposures are therefore
assumed to have similar airmasses. If you have standard star exposures with significantly
different airmasses, then you should use just one of these exposures to generate the
sensitivity function.


.. _coadd3d_skysub:

Sky Subtraction
===============

The default behaviour of PypeIt is to subtract the model sky that is
derived from the science frame during the reduction. If you would like
to turn off sky subtraction, set the following keyword argument (all lowercase):

.. code-block:: ini

    [reduce]
        [[cube]]
            skysub_frame = none

If you would like to use a dedicated sky frame for sky subtraction
that is separate from the science frame, then you need to provide
the relative path+file of the spec2d file that you would like to
use. If you need a different sky frame for different science frames,
then you can specify the ``skysub_frame`` in the ``spec2d`` block of the
``.coadd3d`` file, similar to the way ``scale_corr`` is set in the example
above. In this column, you can also use the keywords ``none`` (do not subtract
the sky of this frame), ``image`` (use the sky model of the science frame), or
``default`` (use the value set in the ``[[cube]]`` block). The processed image of the sky frame is scaled to the exposure time
of the science frame and subtracted pixel by pixel.  Its variance is added
to the variance of the science frame, and its bad pixels (e.g., cosmic rays)
are masked in the datacube; pixels with low counts (``MINCOUNTS``) are not
masked, because they are valid measurements of a faint sky.  If you have
dedicated sky frames, then it is generally
recommended to reduce these frames as if they are regular science
frames, but add the following keyword arguments at the top of your
:ref:`coadd3d_file`:

.. code-block:: ini

    [reduce]
        [[skysub]]
            user_regions = 5:95
    [flexure]
        spec_method = slitcen

This ensures that the innermost 90 percent of pixels in each slit are
used to generate a model of the sky.

.. _coadd3d_gratcorr:

Grating correction
==================

The grating correction is needed if any of the data are recorded
with even a very slightly different setup (e.g. data taken on two
different nights with the same *intended* wavelength coverage,
but the grating angle of the two nights were slightly different).
You can avoid this correction if you generate a sensitivity function
for each of the setups. However, if you have not done this, then
the grating correction is needed. This correction requires that you
have taken calibrations (i.e. flatfields) with the two different
setups, and uses the relative sensitivity of the two flatfields to
estimate the sensitivity correction. By default, the grating correction
will not be applied. If you want to apply the grating correction, you
will need to specify the relative path+file of the Flat calibration
file for each spec2d file. You will need to specify a ``grating_corr``
file for each science frame, in the ``spec2d`` block of the
``.coadd3d`` file:

.. code-block:: ini

    # Read in the data
    spec2d read
                               filename  |  grating_corr
    Science/spec2d_scienceframe_01.fits  |  Calibrations/Flat_A_0_DET01.fits
    Science/spec2d_scienceframe_02.fits  |  Calibrations/Flat_B_1_DET01.fits
    spec2d end

If all spec2d files were reduced with the same Flat calibration file,
then you do not need to specify the grating correction file. Also, if you
generate a sensitivity function for each spec2d file, then you do not need
to specify the grating correction file. The grating correction file is only
needed if you have one sensitivity function for all spec2d files, even though
the spec2d files were acquired with different grating angles.  The
grating correction accounts for the spatial flexure of the pixel flat (see
:ref:`coadd3d_spatflex`).

Astrometric correction
======================

If you would like to perform an astrometric correction, you
need to install `scikit-image`_ (version > 0.17;
see :ref:`installing-pip` or simply install `scikit-image`_ with pip directly). The default
option is to perform the astrometric correction, if a :doc:`calibrations/align`
frame has been computed. To disable the astrometric
correction, set the following keyword argument in your ``coadd3d``
file:

.. code-block:: ini

    [reduce]
        [[cube]]
            astrometric = False

If a :doc:`calibrations/align` frame is not available, then the astrometric
correction will be based on the slit edges.

.. _coadd3d_spatflex:

Spatial flexure
===============

The spatial flexure of each science frame is determined when the frame is
reduced with ``run_pypeit`` (see :ref:`flexure-spatial`), and it is stored in
the frame's ``spec2d`` file.  When constructing a datacube, the spatial flexure
of each frame is accounted for, and no additional input is required:

    - The slit image, and the RA and Dec of every pixel, are evaluated using
      the slit edges of each frame shifted by its spatial flexure.

    - The astrometric alignment traces (see `Astrometric correction`_) are
      shifted by the spatial flexure of each frame *relative* to that of the
      :doc:`calibrations/align` frame.  The spatial flexure of the alignment
      frames is not determined by default, in which case it is assumed to be
      zero.

    - The sky (or relative scale) image of a dedicated sky frame
      (``skysub_frame``; see :ref:`coadd3d_skysub`) or relative
      scale-correction frame (``scale_corr``) is applied to the science frame
      pixel by pixel; it is not resampled.  This is only correct if the slit
      edges of the two frames, including their spatial flexure, are at the
      same position.  If they differ by more than ``spat_flexure_tol`` pixels
      (0.2 by default; see :ref:`cubepar`), an error is raised that gives the
      spatial flexure of both frames.  To accept the difference, increase
      ``spat_flexure_tol`` in the ``[reduce][[cube]]`` block of the coadd3d
      file, or use the sky model (or relative scale) of each science frame
      (``skysub_frame = image`` or ``scale_corr = image``).  If they differ by
      less than the tolerance, a warning gives the largest difference.  If the
      two frames do not have the same number of slits, their spatial flexures
      cannot be compared, and a warning is printed.

    - The grating correction (see :ref:`coadd3d_gratcorr`) is calculated using
      the spatial flexure and wavelength image of the pixel flat, so the
      correction derived from each Flat calibration file does not depend on
      the science frame.  Flat calibration files without the wavelength image
      of the pixel flat (written by previous versions of PypeIt) must be
      regenerated.

The spatial flexure of each input frame is recorded in the header of the
datacube, using the ``SPATFnnn`` keywords, where ``nnn`` is the (1-based) index
of the frame in the ``spec2d`` block of the ``coadd3d`` file.  The value is the
mean spatial flexure (in pixels) of all slit edges, and the comment gives the
range of the spatial flexure of the slit edges.  A value of zero is recorded if
the spatial flexure was not determined.

White light image
=================

A white light image can be generated for the combined frame, or
for each individual frame if ``combine=False``, by setting the
``save_whitelight`` keyword argument. You can set the wavelength
range of the white light image by setting the ``whitelight_range``
keyword argument:

.. code-block:: ini

    [reduce]
        [[cube]]
            save_whitelight = True
            whitelight_range = 5000,6000

White light images are not produced by default. The output filename for
the white light images are given the suffix ``_whitelight.fits``.

.. _coadd3d_offsets:

Spatial alignment with different setups
=======================================

If you have multiple setups that you want to align so that all
pixels are spatially coincident, you must first produce the
datacube that you wish to use as a reference. Then, define the
WCS parameters using the keyword arguments in your ``coadd3d`` file:

.. code-block:: ini

    [reduce]
        [[cube]]
            reference_image = reference_cube_whitelight.fits
            ra_min = 191.398441
            ra_max = 191.401419
            dec_min = 42.634352
            dec_max = 42.639988
            spatial_delta = 0.339462

where these values are printed as terminal output after
``reference_cube.fits`` is generated.

Note that PypeIt is not currently setup to stitch together
cubes covering different wavelength range, but it can coadd
multiple spec2D files into a single datacube if the wavelength
setup overlaps, and the spatial positions are very similar.

Combining multiple datacubes
============================

PypeIt is able to combine standard star frames for flux calibration, and
should not have any difficulty with this. If your science observations are
designed so that there is very little overlap between exposures, you should
not assume that the automatic combination algorithm will perform well. Instead,
you may prefer to output individual data cubes and manually combine the cubes
with some other purpose-built software. If you know the relative offsets very
well, then you can specify these, and PypeIt can combine all frames into a
single combined datacube. This is the recommended approach, provided that you
know the relative offsets of each frame. In the following example, the first
cube is assumed to be the reference cube (0.0 offset in both RA and Dec), and
the second science frame is offset relative to the first by:

.. code-block:: ini

    Delta RA x cos(Dec) = 1.0" W
    Delta Dec = 2.0" N

The offset convention used in PypeIt is that positive offsets translate the RA and Dec
of a frame to higher RA (i.e. more East) and higher Dec (i.e. more North). In the above
example, frame 2 is 1" to the West of frame 1, meaning that we need to move frame 2 by
1" to the East (i.e. a correction of +1"). Similarly, we need to more frame 2 by 2" South
(i.e. a correction of -2"). Therefore, in the above example, the coadd3d file would look
like the following:

.. code-block:: ini

    # User-defined execution parameters
    [rdx]
        spectrograph = keck_kcwi
        detnum = 1
    [reduce]
        [[cube]]
            combine = True
            output_filename = BB1245p4238_datacube.fits
            alignment_method = user

    # Read in the data
    spec2d read
                               filename  |  ra_offset | dec_offset
    Science/spec2d_scienceframe_01.fits  |  0.0       | 0.0
    Science/spec2d_scienceframe_02.fits  |  1.0       | -2.0
    spec2d end

.. _coadd3d_datamodel:

Current Coadd3D Data Model
==========================

The output is a single fits file that contains a datacube, and
a cube with the same shape that stores the variance. The units
are stored in the ``FLUXUNIT`` header keyword.

Here is a short python script that will allow you to read in and
plot a wavelength slice of the cube:

.. code-block:: python

    from matplotlib import pyplot as plt
    from astropy.visualization import ZScaleInterval, ImageNormalize
    from pypeit.coadd3d import DataCube

    filename = "datacube.fits"
    cube = DataCube.from_file(filename)
    flux_cube = cube.flux  # Flux datacube
    error_cube = cube.sig  # Errors associated with each voxel of the flux datacube
    ivar_cube = cube.ivar  # Inverse variance cube
    wcs = cube.wcs
    wave_slice = 1000
    norm = ImageNormalize(flux_cube[wave_slice,:,:], interval=ZScaleInterval())
    fig = plt.figure()
    fig.add_subplot(111, projection=wcs, slices=('x', 'y', wave_slice))
    plt.imshow(flux_cube[wave_slice,:,:], origin='lower', cmap=plt.cm.viridis, norm=norm)
    plt.xlabel('RA')
    plt.ylabel('Dec')
    plt.show()
