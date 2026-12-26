"""
Slits shown by the PypeIt viewer: the table of slits and their edges.

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst
"""
import numpy as np

from pypeit import log
from pypeit import PypeItError
from pypeit import slittrace
from pypeit.display import display
from pypeit.display.viewer.state import Overlay


class SlitTable:
    r"""
    The slits listed in the slit table of a view plugin.

    Parameters
    ----------
    left, right : :class:`numpy.ndarray`
        Left and right edges of the slits, exactly as drawn, with shape
        :math:`(N_{\rm spec}, N_{\rm slits})`.
    slit_ids : array-like, optional
        Slit (or order) IDs.  If None, the slits are numbered from 0.
    maskdef_ids : array-like, optional
        Slit-mask design IDs.  Ignored if None or of the wrong length.
    id_name : :obj:`str`, optional
        What the IDs are, e.g. ``'Slit'`` or ``'Order'``.
    """
    def __init__(self, left, right, slit_ids=None, maskdef_ids=None, id_name='Slit'):
        self.left = np.atleast_2d(np.asarray(left, dtype=float).T).T
        self.right = np.atleast_2d(np.asarray(right, dtype=float).T).T
        if self.left.shape != self.right.shape:
            raise PypeItError('The left and right slit edges must have the same shape.')
        nslits = self.left.shape[1]
        self.ids = np.arange(nslits) if slit_ids is None else np.atleast_1d(slit_ids)
        _maskdef = None if maskdef_ids is None else np.atleast_1d(maskdef_ids)
        self.maskdef_ids = None if _maskdef is None or _maskdef.size != nslits else _maskdef
        self.id_name = id_name

    @property
    def nslits(self):
        """
        Number of slits.
        """
        return self.left.shape[1]

    def rows(self):
        """
        Describe each slit for the table.

        Returns
        -------
        :obj:`list`
            One dictionary per slit, with its index in the table
            (``index``), its ``id``, its ``maskdef_id`` (None if unknown), and
            its spatial center (``center``) and width (``width``) at the middle
            of the spectral range, in pixels.
        """
        mid = self.left.shape[0] // 2
        rows = []
        for i in range(self.nslits):
            maskdef_id = None if self.maskdef_ids is None else self.maskdef_ids[i]
            rows.append(
                dict(
                    index=i, id=_as_scalar(self.ids[i]),
                    maskdef_id=None if maskdef_id is None else _as_scalar(maskdef_id),
                    center=float(0.5*(self.left[mid,i] + self.right[mid,i])),
                    width=float(self.right[mid,i] - self.left[mid,i])
                )
            )
        return rows

    def position(self, index, spec=None):
        """
        Return the spatial center and width of a slit at a spectral position.

        Parameters
        ----------
        index : :obj:`int`
            Index of the slit in the table.
        spec : :obj:`float`, optional
            Spectral position (pixel).  If None or outside the spectral range,
            use the middle of the spectral range.

        Returns
        -------
        :obj:`tuple`
            The spatial center, the spectral position used (``spec`` itself,
            if it is within the spectral range), and the width of the slit,
            in pixels.  The center and width are those at the nearest
            spectral row.
        """
        nspec = self.left.shape[0]
        if spec is None or not 0 <= spec <= nspec - 1:
            spec = float(nspec // 2)
        row = int(np.round(spec))
        left, right = self.left[row,index], self.right[row,index]
        return float(0.5*(left + right)), float(spec), float(right - left)

    def max_width(self):
        """
        Return the width of the widest slit at the middle of the spectral
        range, in pixels.
        """
        mid = self.left.shape[0] // 2
        return float(np.max(self.right[mid] - self.left[mid]))


def _as_scalar(value):
    """
    Convert a numpy scalar to a python scalar for display in a table.
    """
    return value.item() if isinstance(value, np.generic) else value


def find_slits_file(calib_key, calib_dir, directory):
    """
    Find the slits file associated with a calibration.

    The default slits file name is looked for first in the calibration
    directory recorded in the calibration file, and then in ``directory``,
    which allows for calibrations that were moved after they were made.

    Parameters
    ----------
    calib_key : :obj:`str`
        Calibration key, e.g. ``A_0_DET01``.  If None, no file is looked for.
    calib_dir : :obj:`str`
        Calibration directory recorded in the calibration file.  Can be None.
    directory : :class:`pathlib.Path`
        Directory of the calibration file being shown.

    Returns
    -------
    :class:`pathlib.Path`
        The slits file, or None if it was not found.  A warning is logged if
        it was not found.
    """
    if calib_key is None:
        log.warning('Calibration key unknown; cannot find the slits file.')
        return None
    directories = [directory] if calib_dir is None else [calib_dir, directory]
    candidates = [
        slittrace.SlitTraceSet.construct_file_name(calib_key, calib_dir=d) for d in directories
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    log.warning(
        'Could not find the slits file; looked for: '
        f'{", ".join(str(c) for c in candidates)}.  Slit edges will not be shown.'
    )
    return None


def read_slits(slits_file, chk_version=True):
    """
    Read a slits file to overlay on a display, if possible.

    Parameters
    ----------
    slits_file : :class:`pathlib.Path`
        The slits file.  If None, nothing is read.
    chk_version : :obj:`bool`, optional
        Perform strict version checking when reading the file.

    Returns
    -------
    :class:`~pypeit.slittrace.SlitTraceSet`
        The slits, or None if ``slits_file`` is None or the file could not be
        read.  A warning is logged if the file could not be read.
    """
    if slits_file is None:
        return None
    try:
        return slittrace.SlitTraceSet.from_file(slits_file, chk_version=chk_version)
    except (PypeItError, OSError, TypeError, ValueError, KeyError) as e:
        # Files written by older versions of PypeIt can fail in several ways
        log.warning(f'Could not read {slits_file}; slit edges will not be shown.  ({e})')
        return None


def slit_overlay(slits, shape=None):
    """
    Return the overlay and slit table for the unmasked slits of a
    :class:`~pypeit.slittrace.SlitTraceSet`.

    Parameters
    ----------
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
        The slits.
    shape : :obj:`tuple`, optional
        Shape of the image the slits are drawn on.  If its binning differs
        from that of the slits, the edges are rescaled to it.

    Returns
    -------
    :obj:`tuple`
        The :class:`Overlay` of the slit edges and IDs and the
        :class:`SlitTable`; both are None if there are no unmasked slits.
    """
    left, right, mask = slits.select_edges()
    gpm = mask == 0
    if not np.any(gpm):
        log.warning('All slits are masked; no slit edges are shown.')
        return None, None
    left, right = left[:,gpm], right[:,gpm]
    if shape is not None and shape != (slits.nspec, slits.nspat):
        # Rescale the edges to the binning of the image
        spec_fac, spat_fac = shape[0] / slits.nspec, shape[1] / slits.nspat
        spec = np.arange(shape[0], dtype=float) / spec_fac
        left = np.stack(
            [
                np.interp(spec, np.arange(slits.nspec), left[:,i]) * spat_fac
                for i in range(left.shape[1])
            ], axis=1
        )
        right = np.stack(
            [
                np.interp(spec, np.arange(slits.nspec), right[:,i]) * spat_fac
                for i in range(right.shape[1])
            ], axis=1
        )
    ids = slits.slitord_id[gpm]
    maskdef_ids = None if slits.maskdef_id is None else slits.maskdef_id[gpm]
    overlay = Overlay(
        'Slit edges', 'pypeit_slits', display.show_slits, left=left, right=right, slit_ids=ids,
        maskdef_ids=maskdef_ids
    )
    table = SlitTable(
        left, right, slit_ids=ids, maskdef_ids=maskdef_ids,
        id_name='Order' if slits.pypeline == 'Echelle' else 'Slit'
    )
    return overlay, table
