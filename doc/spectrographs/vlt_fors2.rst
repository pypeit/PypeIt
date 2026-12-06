.. include:: ../include/links.rst

.. _vlt_fors2:

*********
VLT FORS2
*********

Overview
========

This file summarizes several instrument-specific settings that are related to
the VLT/FORS2 spectrograph (``vlt_fors2``).

Observing modes
===============

``PypeIt`` supports the three FORS2 spectroscopic modes, distinguished by the
``HIERARCH ESO INS MODE`` header card:

- ``LSS``: long-slit spectroscopy;
- ``MOS``: multi-object spectroscopy with the movable slitlets;
- ``MXU``: multi-object spectroscopy with a laser-cut slit mask.

ESO delivers each of the two FORS2 CCDs (``CHIP1`` and ``CHIP2``) in a separate
file.  The chip is a configuration key (the ``detector`` column of the
:ref:`pypeit_file`), so frames from the two chips are assigned to different
setups by :ref:`pypeit_setup` and are reduced independently.

Metadata
--------

The observing mode is recorded in the ``mode`` column of the :ref:`pypeit_file`
and in the headers of the output files.  It is *not* a configuration key.  The
``decker`` depends on the mode:

- ``LSS`` and ``MOS``: the first of ``HIERARCH ESO INS SLIT NAME``, ``HIERARCH
  ESO SEQ SPEC TARG`` and ``HIERARCH ESO INS MOS CHECKSUM`` present in the
  header;
- ``MXU``: the mask ID, ``HIERARCH ESO INS MASK ID`` (e.g., ``+922212``).

PypeIt files written before the ``mode`` column was added remain valid.

MXU slit-mask design
====================

FORS2 MXU frames record the slit-mask design in their headers, so the design
can be matched to the traced slits without a separate mask file; see
:ref:`slitmask_ids_report`.  For MXU data, the following parameters are set by
default:

.. code-block:: ini

    [calibrations]
        [[slitedges]]
            use_maskdesign = True
    [reduce]
        [[slitmask]]
            assign_obj = True

Design information
------------------

The design is read from the ``HIERARCH ESO INS MOSn`` cards (``RA``, ``DEC``,
``XPOS``, ``YPOS``, ``LEN``, ``WID``, ``POSANG``, ``SHAPE``) and the ``HIERARCH
ESO INS TARGn NAME`` cards, where ``n`` is the slit number used as the
``maskdef_id``:

- The predicted slit positions on the detector are computed from ``YPOS`` and
  ``LEN``, using the nominal focal-plane scale of 528 µm/arcsec.  The
  cross-correlation with the traced slit edges fits an offset and a scale, which
  absorbs small differences from this nominal scale.
- The position angle of the mask is computed from the slit coordinates, not
  from ``HIERARCH ESO INS MASK POSANG``, because that card is undefined (9999)
  in the daytime calibrations.
- Only rectangular slits (``SHAPE = STRAIGHT``) are matched.  Curved and
  circular apertures are skipped with a warning.  Tilted slits (``POSANG`` not
  0) are included, but they have not been tested on real data.

Reference slits
---------------

The apertures named ``refslit`` (``HIERARCH ESO INS TARGn NAME``) are the
pre-defined reference slits used to align the mask.  If a frame has no target
names, apertures with ``LEN`` of 1 arcsec or less are treated as reference
slits.  These slits are too short to be traced, so they are not expected on the
detector during the design matching, and no objects are assigned to them.

Object names and coordinates
----------------------------

The design does not record the position of the target within its slit, so the
expected position of each target is the slit center, and the assigned RA and
Dec are those of the slit center.  Objects are named
``<maskid>_<slit>_<target>``, e.g., ``922212_107_1524`` for target ``1524`` in
slit 107 of mask ``+922212``; without a target name, they are named
``<maskid>_<slit>``.

As for the other instruments (see :ref:`radec_object_report`), a detected object
is given the target name only if it lies within ``obj_toler`` (default 1 arcsec;
see :ref:`slitmaskpar`) of the expected position, after allowing for the
uncertainty of the slit matching and the object size.  Any other object in the
slit is labeled ``SERENDIP``, and its RA and Dec are computed from its offset
along the slit.  As a consequence:

- A target that is not centered in its slit may be labeled ``SERENDIP``.
- In observations dithered along the slit, the targets are offset from the
  slit centers.  ``PypeIt`` measures this offset from objects detected above
  ``snr_thrshd`` (see :ref:`slitmaskpar`).  If none is that bright, the offset
  is assumed to be zero and the targets may be labeled ``SERENDIP``.  In this
  case, set ``slitmask_offset`` (in pixels) or ``bright_maskdef_id`` in your
  :ref:`pypeit_file`:

  .. code-block:: ini

      [reduce]
          [[slitmask]]
              slitmask_offset = 6.

Undetected targets
------------------

``extract_missing_objs`` is ``False`` by default, so targets that are not
detected are not extracted.  Setting it to ``True`` forces an extraction at the
slit center, which may not be the position of the target.  For faint targets,
consider a :ref:`manual` instead.

