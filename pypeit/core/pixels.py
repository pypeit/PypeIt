""" Routines related to mapping pixels to physical positions

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst

"""
from IPython import embed

import numpy as np

from pypeit import log
from pypeit import PypeItError


def phys_to_pix(array, pixlocn, axis):
    """
    Generate an array of physical pixel coordinates

    Parameters
    ----------
    array : `numpy.ndarray`_
      An array of physical pixel locations
    pixlocn : `numpy.ndarray`_
      A 3D array containing the x center, y center, x width and y width of each pixel.
    axis : int
      The axis that the input array probes

    Returns
    -------
    pixarr : `numpy.ndarray`_
      The pixel locations of the input array (as seen on a computer screen)
    """
    if len(array.shape) > 2:
        raise PypeItError('Input array must have two dimensions or less!')
    _array = np.atleast_2d(array)
    doravel = len(array.shape) != 2

    diff = pixlocn[:,0,0] if axis == 0 else pixlocn[0,:,1]

    pix = np.argmin(np.absolute(_array[:,:,None] - diff[None,None,:]), axis=2).astype(int)
    return pix.ravel() if doravel else pix



def slit_column_bounds(slit_left, slit_righ, thismask):
    """
    Compute the minimal spatial column slice enclosing a slit mask and edges.

    The returned ``(c0, c1)`` bounds enclose every ``True`` pixel in
    ``thismask`` as well as the full spatial span of ``slit_left`` and
    ``slit_righ`` (clamped to ``[0, nspat]``), so calling
    :func:`ximg_and_edgemask` on ``thismask[:,c0:c1]`` with edges shifted by
    ``-c0`` produces results identical to slicing a full-frame call.

    Parameters
    ----------
    slit_left : :class:`numpy.ndarray`
        Left slit boundary in pixels, shape ``(nspec,)`` or ``(nspec, 1)``.
    slit_righ : :class:`numpy.ndarray`
        Right slit boundary in pixels, shape ``(nspec,)`` or ``(nspec, 1)``.
    thismask : :class:`numpy.ndarray`
        Boolean mask of shape ``(nspec, nspat)`` selecting pixels on the slit.

    Returns
    -------
    c0 : :obj:`int`
        Inclusive lower spatial column index.
    c1 : :obj:`int`
        Exclusive upper spatial column index (``0`` if ``thismask`` is empty).
    """
    nspat = thismask.shape[1]
    if nspat == 0:
        return 0, 0
    col_any = np.any(thismask, axis=0)
    if not np.any(col_any):
        return 0, 0
    nz_cols = np.flatnonzero(col_any)
    mask_c0 = int(nz_cols[0])
    mask_c1 = int(nz_cols[-1]) + 1
    min_edge = min(float(np.min(slit_left)), float(np.min(slit_righ)))
    max_edge = max(float(np.max(slit_left)), float(np.max(slit_righ)))
    edge_c0 = int(np.clip(np.floor(min_edge), 0, nspat - 1))
    edge_c1 = int(np.clip(np.ceil(max_edge), 0, nspat - 1)) + 1
    return min(mask_c0, edge_c0), max(mask_c1, edge_c1)


# ToDO rewrite this function to use images rather than loops as in flat_fit.py
# TODO: This is used by core/extract.py and core/skysub.py.
# Flat-fielding now uses SlitTraceSet methods instead. Merge the usage?
def ximg_and_edgemask(lord_in, rord_in, slitpix, trim_edg=(3,3), xshift=0.):
    """
    Generate the ximg and edgemask frames

    Parameters
    ----------
    lord_in : `numpy.ndarray`_
        Array containing the left trace. This can either be a 2-d array with shape (nspec, nTrace)
        for multiple traces, or simply a 1-d array with shape  (nspec) for a single trace.

    rord_in : `numpy.ndarray`_
        Array containing the right trace. This can either be a 2-d array with shape (nspec, nTrace)
        for multiple traces, or simply a 1-d array with shape  (nspec) for a single trace.

    slitpix : `numpy.ndarray`_
        Image with shape (nspec, nspat) specifying pixel locations. This is created by core_slit_pixels above.

    trim_edg : tuple 
        How much to trim off each edge of each slit in pixels.
        integer or floats

    xshift : float, optional
        Future implementation may need to shift the edges

    Returns
    -------
    ximg : `numpy.ndarray`_
      Specifies spatial location of pixel in its own slit
      Scaled from 0 to 1
    edgemask : ndarray, bool
      True = Masked because it is too close to the edge
    """
    # Generate the output image and edge-trimming mask.  Pixels outside the slit
    # edges are treated as being 0 pixels from the edge, so they are flagged if any
    # trimming is requested.
    ximg = np.zeros_like(slitpix, dtype=float)
    nspec, nspat = slitpix.shape
    default_edge = bool((0.0 < trim_edg[0]) or (0.0 < trim_edg[1]))
    is_edge = np.full(slitpix.shape, default_edge, dtype=bool)
    if nspec == 0 or nspat == 0:
        return ximg, (slitpix > 0) & is_edge

    # Allow lord and rord to be either (nspec, nslit) or 1D (nspec,)
    if lord_in.ndim == 2:
        nslit = lord_in.shape[1]
        lord = lord_in
        rord = rord_in
    else:
        nslit = 1
        lord = lord_in.reshape(lord_in.size, 1)
        rord = rord_in.reshape(rord_in.size, 1)

    nrows = lord.shape[0]
    for islit in range(nslit):
        l_col = lord[:,islit]
        r_col = rord[:,islit]
        xsize = r_col - l_col
        if np.any(xsize <= 0.):
            meds = np.median(xsize)
            log.warning('Something goofy in slit # {:d}'.format(islit))
            log.warning('Probably a bad slit (e.g. a star box)')
            log.warning('It is best to expunge this slit')
            log.warning('Proceed at your own risk, with a slit width of {}'.format(meds))
            log.warning('Or set meds to your liking')

        # First and last (inclusive) column within the slit for each row
        ix1 = np.clip(np.ceil(l_col).astype(int), 0, nspat - 1)
        ix2 = np.clip(np.trunc(r_col).astype(int), 0, nspat - 1)
        valid_rows = ix1 <= ix2
        if not np.any(valid_rows):
            continue

        c0 = int(np.min(ix1[valid_rows]))
        c1 = int(np.max(ix2[valid_rows])) + 1
        cols = np.arange(c0, c1, dtype=int)
        in_slit = (cols[None,:] >= ix1[:,None]) & (cols[None,:] <= ix2[:,None])

        # Distance in pixels from the left and right edges
        pl = cols[None,:] - l_col[:,None]
        pr = (r_col[:,None] - ix2[:,None]) + (ix2[:,None] - cols[None,:])
        safe_xsize = np.where(valid_rows, xsize, 1.0)
        xi = pl / safe_xsize[:,None]
        edge_sub = (pl < trim_edg[0]) | (pr < trim_edg[1])

        if np.all(in_slit):
            ximg[:nrows,c0:c1] = xi
            is_edge[:nrows,c0:c1] = edge_sub
        else:
            ximg_sub = ximg[:nrows,c0:c1]
            ximg_sub[in_slit] = xi[in_slit]
            edge_view = is_edge[:nrows,c0:c1]
            edge_view[in_slit] = edge_sub[in_slit]

    edgemask = (slitpix > 0) & is_edge
    return ximg, edgemask


