""" Module for flexure routines

.. include common links, assuming primary doc root is up one directory
.. include:: ../include/links.rst

"""
import copy

from IPython import embed
from matplotlib import gridspec
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy import interpolate
from scipy import ndimage
from scipy import optimize
from scipy import signal

from pypeit import log
from pypeit import onespec
from pypeit import PypeItError
from pypeit import utils
from pypeit import wavemodel
from pypeit.core import arc
from pypeit.core import extract
from pypeit.core import fitting
from pypeit.core import parse
from pypeit.core import skyspec
from pypeit.core import trace
from pypeit.core.wavecal import autoid


def spat_flexure_edge_match(sci_edges, slits_edges, spat_flexure, tol=2):
    """
    Calculate the fraction of the traced slit-edge pixels that coincide with
    an edge detected in an image, after shifting the traced edges by the
    measured spatial flexure.

    A traced edge pixel is matched if the image has a detected edge of the
    same type (left or right) in the same spectral row, within ``tol``
    pixels of the shifted traced edge.

    Args:
        sci_edges (`numpy.ndarray`_):
            Image of the edges detected in the science (or calibration)
            frame, with left edges set to -1, right edges set to 1, and 0
            elsewhere; see :func:`~pypeit.core.trace.detect_slit_edges`.
        slits_edges (`numpy.ndarray`_):
            Image of the traced slit edges, with the same format and shape
            as ``sci_edges``.
        spat_flexure (:obj:`float`):
            The spatial flexure (in pixels) of the slits in the image,
            relative to the traced slits.
        tol (:obj:`int`, optional):
            The matching tolerance in pixels.

    Returns:
        :obj:`float`: The fraction of the traced slit-edge pixels that are
        matched.  This is 0 if there are no traced slit-edge pixels.
    """
    ntrace = np.sum(slits_edges != 0)
    if ntrace == 0:
        return 0.
    ishift = int(np.round(spat_flexure))
    nspat = slits_edges.shape[1]
    nmatch = 0
    for side in [-1, 1]:
        # Detected edges of this type, grown by +/- tol pixels
        _sci = ndimage.maximum_filter1d((sci_edges == side).astype(np.uint8), size=2*tol+1,
                                        axis=1) > 0
        # Traced edges of this type, shifted by the spatial flexure.  Edges
        # shifted off the detector are not matched.
        _trace = np.zeros_like(_sci)
        if abs(ishift) < nspat:
            if ishift >= 0:
                _trace[:, ishift:] = slits_edges[:, :nspat-ishift] == side
            else:
                _trace[:, :ishift] = slits_edges[:, -ishift:] == side
        nmatch += np.sum(_sci & _trace)
    return nmatch / ntrace


def _remove_edge_markers(edges_img, left, right, remove, tol=2):
    """
    Remove the markers of selected slit edges from an image of edge markers.

    Args:
        edges_img (`numpy.ndarray`_):
            Image of the edge markers, with left edges set to -1, right edges
            set to 1, and 0 elsewhere; see
            :func:`~pypeit.core.trace.detect_slit_edges`.
        left, right (`numpy.ndarray`_):
            Spatial positions of the left and right slit edges, with shape
            (nspec, nslits), where nspec is the number of rows of
            ``edges_img``.
        remove (`numpy.ndarray`_):
            Boolean array with shape (nslits, 2), which is True for the left
            (first column) and right (second column) edges whose markers are
            removed.
        tol (:obj:`int`, optional):
            Markers of the same side (left or right) within this many pixels
            of the rounded edge position are removed.

    Returns:
        `numpy.ndarray`_: A copy of ``edges_img`` without the markers of the
        selected edges.
    """
    out = edges_img.copy()
    nspec, nspat = out.shape
    rows = np.repeat(np.arange(nspec)[:, None], 2*tol+1, axis=1)
    offsets = np.arange(-tol, tol+1)[None, :]
    for i, (edges, side) in enumerate([(left, -1), (right, 1)]):
        for slit_idx in np.where(remove[:, i])[0]:
            cols = np.clip(np.round(edges[:, slit_idx]).astype(int)[:, None] + offsets, 0, nspat-1)
            match = out[rows, cols] == side
            out[rows[match], cols[match]] = 0
    return out


def spat_flexure_shift(sciimg, slits, method="detector", bpm=None, maxlag=20, sigdetect=10.,
                       minfrac=0., min_refined_frac=0.25, fallback_match_frac=0.5,
                       refine_max_rows=1000, outlier_nsig=4., outlier_min_tol=0.25,
                       return_gpm=False, debug=False):
    """
    Calculate the flexure shift (in detector pixels) in the spatial dimension
    between the slitmask and the science image.

    The spatial flexure is always measured relative to the *initial* (traced)
    slit edges, so that everything is relative to the initial slits (otherwise,
    e.g., the WaveTilts could get out of sync with science images).  The edges
    of the slits in the image are at the positions of the traced edges (shifted
    by the flexure), so the tweaked edges (which are defined by the slit
    illumination profile, and can be inset from the traced edges by a few
    pixels) are not used.

    Only the slit edges that were traced in the trace image are used to
    measure the spatial flexure (see
    :func:`~pypeit.slittrace.SlitTraceSet.traced_edges`); the edges that were
    inserted (e.g., at the detector boundary, when only one edge of a long slit
    is on the detector) are not visible in the image.  An inserted edge is
    assigned the spatial flexure of the other edge of its slit (or the
    detector-level spatial flexure).  If no slit edges were traced (e.g., the
    slits were placed at the detector boundaries because no edges were found),
    no spatial flexure is applied.

    The detector-level spatial flexure is the average of the peaks of the
    cross-correlations of the left and right edges detected in the image with
    the traced left and right edges, respectively.  The positions of the edges
    detected in the image and of the traced edges are both offset from the
    steepest flux gradient (outwards), by amounts that depend on the width of
    the edges, so that the peak of each cross-correlation is biased by up to
    about a pixel, with opposite signs for the left and right edges; the
    average of the two peaks cancels these biases.  For the same reason, if
    the traced edges are all on one side of the slits (e.g., a long slit cut
    by the detector boundary), the detector-level spatial flexure is biased,
    so it is replaced by the shifts of the refined traced edges (see below),
    for all methods.  If the peaks of the left- and right-edge
    cross-correlations differ by more than 2.5 pixels, and fewer than
    ``fallback_match_frac`` of the traced edge pixels of at least one side are
    matched at its peak (see :func:`spat_flexure_edge_match`), at least one of
    the peaks is spurious (e.g. because the edges of one side are poorly
    detected), and the peak of the cross-correlation of all edges (left and
    right edges together, penalizing the matches of left with right edges) is
    used instead.  If both sides are clearly detected, the slits in the image
    are narrower or wider than the traced slits, and the average of the two
    peaks (the shift of the slit centers) is used, with a warning.  The peak
    of each cross-correlation, and the fraction of the traced edge pixels of
    each side that it matches, are logged.

    Args:
        sciimg (`numpy.ndarray`_):
            Science image
        slits (:class:`pypeit.slittrace.SlitTraceSet`):
            Slits object
        method (:obj:`str`, optional):
            Method to use to calculate the spatial flexure shift. Options
            are 'detector' (default), 'slit', 'edge', 'leftedge', and
            'rightedge'. The 'detector' method calculates a single shift for
            all slits simultaneously. All other methods start from the
            'detector' shift and then refine it using the maximum flux
            gradient at the slit edges: the 'slit' method calculates the
            shift for each slit independently (the average of the left and
            right edge shifts), the 'edge' method calculates the shift for
            each slit edge independently, and the 'leftedge' ('rightedge')
            method calculates the shift of the left (right) edge of each
            slit and applies the same shift to the other edge.  If the
            traced edges are all on one side of the slits, all methods
            refine the traced edges, and each slit is assigned the shift of
            its traced edge (traced edges that cannot be refined are
            assigned the median shift of the refined edges; if none of them
            can be refined, see ``fallback_match_frac``).  For all
            methods, if the slit edges are deemed to be undetected (see
            ``minfrac`` and ``min_refined_frac``), no spatial flexure is
            applied (the returned shifts are all zero).
        bpm (`numpy.ndarray`_, optional):
            Bad pixel mask (True = Bad)
        maxlag (:obj:`int`, optional):
            Maximum flexure searched for
        sigdetect (:obj:`float`, optional):
            Sigma threshold above fluctuations for the slit detection
            in the collapsed sobel image
        minfrac (:obj:`float`, optional):
            Minimum fraction of the traced slit-edge pixels that must
            coincide (within 2 pixels) with an edge detected in the image,
            after shifting the traced edges by the measured detector-level
            spatial flexure; see :func:`spat_flexure_edge_match`.  If the
            fraction is smaller, the slit edges are deemed to be undetected
            in the image (e.g. because the exposure is too faint), and no
            spatial flexure is applied.  Set to 0 (the default) to disable
            this check.
        min_refined_frac (:obj:`float`, optional):
            Only used by the 'slit', 'edge', 'leftedge' and 'rightedge'
            methods.  Minimum fraction of the traced slit edges (of the
            slits used to measure the flexure) that must be refined
            successfully, starting from the detector-level spatial flexure.
            If fewer edges can be refined (i.e. no edge is found within the
            search window of :func:`~pypeit.core.trace.refine_edge` for most
            edges), the slit edges are deemed to be undetected in the image
            (e.g. because the exposure is too faint, so that the peak of
            the cross-correlation is spurious), and no spatial flexure is
            applied, unless the detector-level cross-correlation clearly
            detected the edges (see ``fallback_match_frac``).  Set to 0 to
            disable this check.  Not used if the traced edges are all on one
            side of the slits (then, the slit edges are deemed to be
            undetected only if none of the traced edges can be refined, and
            the detector-level cross-correlation did not clearly detect them;
            see ``fallback_match_frac``).
        fallback_match_frac (:obj:`float`, optional):
            Only used if fewer than ``min_refined_frac`` of the slit edges
            could be refined (or, if the traced edges are all on one side of
            the slits, if none of them could be refined).  If at least this
            fraction of the traced slit-edge pixels coincide with an edge
            detected in the image at the detector-level spatial flexure (see
            :func:`spat_flexure_edge_match`), the slit edges are clearly
            visible (but too faint, or too irregular, to refine each edge),
            so the detector-level spatial flexure is adopted for all slit
            edges, instead of no flexure.  Also used if the peaks of the left-
            and right-edge cross-correlations are inconsistent (they differ by
            more than 2.5 pixels): if at least this fraction of the traced
            edge pixels of each side are matched at its peak, both peaks are
            genuine, and their average is used; otherwise, the peak of the
            cross-correlation of all edges is used.
        refine_max_rows (:obj:`int`, optional):
            Maximum number of spectral rows used to refine each slit edge;
            see :func:`~pypeit.core.trace.refine_edge`.  The rows are evenly
            spaced, so fewer rows can miss the brightest rows of
            line-dominated images (e.g. arcs), which makes the refined edges
            less reliable.
        outlier_nsig (:obj:`float`, optional):
            Only used when the slit edges are refined.  Refined slit edges
            whose spatial flexure differs from that of the other edges on
            the same side of the slits by more than ``outlier_nsig`` times
            their (robust) scatter, or by more than ``outlier_min_tol``
            pixels if that is larger, are rejected, and their spatial
            flexure is interpolated from the other edges; see
            :func:`reject_edge_spat_flexure_outliers`.
        outlier_min_tol (:obj:`float`, optional):
            Minimum difference (in pixels) for a refined slit edge to be
            rejected; see ``outlier_nsig``.
        return_gpm (:obj:`bool`, optional):
            Also return a boolean array identifying the slit edges for
            which the spatial flexure was measured.
        debug (:obj:`bool`, optional):
            Run in debug mode

    Returns:
        `numpy.ndarray`_: The spatial flexure shift (in pixels) relative to
        the slits.  The shape is (nslits, 2), where the first (second)
        column provides the shift of the left (right) edge of each slit.
        Inserted slit edges are assigned the spatial flexure of the other
        (refined) edge of their slit.  Other slit edges that could not be
        refined (or that belong to slits excluded from the flexure
        calculation) are assigned the detector level spatial flexure (or,
        if the traced edges are all on one side of the slits, the median
        shift of the refined edges), and refined slit edges that are
        inconsistent with the other edges are assigned the spatial flexure
        interpolated from the other edges (see ``outlier_nsig``).  If
        ``return_gpm`` is True, a boolean array with the same shape is also
        returned, which is True for the slit edges where the spatial flexure
        was measured (i.e. it is False for the rejected edges), including
        the inserted edges that are assigned the measured spatial flexure of
        the other edge of their slit.  For the ``detector`` method (or if
        the detector-level flexure is adopted because too few edges could be
        refined; see ``fallback_match_frac``), this is True for all traced
        edges of the slits used to measure the flexure.  If the slit edges
        are deemed to be undetected (see ``minfrac`` and
        ``min_refined_frac``), this is False for all edges.

    Raises:
        PypeItError: Raised if the method is not recognized.
    """
    valid_methods = ['detector', 'slit', 'edge', 'leftedge', 'rightedge']
    if method not in valid_methods:
        raise PypeItError(f'Unknown spatial flexure method: {method}.  Options are: '
                          f'{", ".join(valid_methods)}')
    log.info("Measuring spatial flexure")

    # Slits excluded from the flexure calculation
    bad_slits = slits.bitmask.flagged(slits.mask, and_not=slits.bitmask.exclude_for_spat_flexure)
    # The slit edges (of the slits used to measure the flexure) that were
    # traced, as opposed to inserted (e.g. at the detector boundary).  Only
    # the traced edges can be expected to be visible in the image.
    traced = slits.traced_edges() & np.logical_not(bad_slits)[:, None]
    inserted = np.logical_not(slits.traced_edges()) & np.logical_not(bad_slits)[:, None]
    ntraced = np.sum(traced, axis=0)
    if np.sum(ntraced) == 0:
        log.warning(
            'None of the slit edges on this detector were traced in the trace image (e.g., the '
            'slits were placed at the detector boundaries because no slit edges were found; see '
            'the "bound_detector" parameter of the slit-edge tracing), so the spatial flexure '
            'cannot be measured.\nAssuming there is NO SPATIAL FLEXURE.'
        )
        total_flexure = np.zeros((slits.nslits, 2), dtype=float)
        gpm = np.zeros((slits.nslits, 2), dtype=bool)
        return (total_flexure, gpm) if return_gpm else total_flexure
    # Are the traced edges all on one side of the slits?
    one_sided = np.sum(ntraced > 0) == 1

    # Mask -- Includes short slits and those excluded by the user (e.g. ['rdx']['slitspatnum'])
    # NOTE: The global padding of the slit edges (see the ``pad`` parameter of
    # EdgeTracePar) is removed, so that the template edges are at the traced
    # edges.
    nopad = -slits.get_pad()
    slitmask = slits.slit_img(pad=nopad, initial=True,
                              exclude_flag=slits.bitmask.exclude_for_spat_flexure)
    onslits = slitmask != -1

    # The factor of 1000 is for the significance of detection below (sigdetect=1).
    corr_slits = 1000*onslits.astype(float)

    _sciimg = sciimg if slitmask.shape == sciimg.shape \
                else arc.resize_mask2arc(slitmask.shape, sciimg)
    _corr_slits = corr_slits if slitmask.shape == corr_slits.shape \
                else arc.resize_mask2arc(slitmask.shape, corr_slits)

    # mask (as much as possible) the objects on the slits to help the cross-correlation
    # need to copy the bpm to avoid changing the input bpm
    _bpm = np.zeros_like(_sciimg, dtype=int) if bpm is None else copy.deepcopy(bpm)
    for i in range(slits.nslits):
        left_edge = np.round(slits.left_init[:, i]).astype(int)
        right_edge = np.round(slits.right_init[:, i]).astype(int)
        for j in range(_sciimg.shape[0]):
            # mask the region between the left and right edges leaving a margin of maxlag pixels
            if left_edge[j]+maxlag < right_edge[j]-maxlag:
                _bpm[j, max(left_edge[j]+maxlag, 0):max(right_edge[j]-maxlag, 0)] = 1

    # Create Sobel images of the science image and check edges have been detected
    sci_sobel, sci_edges = trace.detect_slit_edges(_sciimg, bpm=_bpm, sigdetect=sigdetect)
    # Create Sobel images of the slit edges
    slits_sobel, slits_edges = trace.detect_slit_edges(_corr_slits, bpm=bpm, sigdetect=1)
    # Remove the inserted edges from the template: they are not visible in
    # the image
    if np.any(inserted):
        left, right, _ = slits.select_edges(initial=True, pad=nopad)
        slits_edges = _remove_edge_markers(slits_edges, left, right, inserted)

    # Cross-correlate the left (right) edges detected in the image with the
    # traced left (right) edges.  The edge images are single-pixel markers,
    # so (close to the peak) each cross-correlation is a histogram of the
    # (integer) lags between the detected and traced edges in each spectral
    # row, and the sub-pixel flexure is given by the centroid of the peak.
    # The edges detected in the image and the traced edges are both offset
    # from the steepest flux gradient, outwards, by amounts that depend on the
    # width of the edges, so the peaks of the left- and right-edge
    # cross-correlations are biased in opposite directions; their average
    # cancels the biases (whatever the number of edges on either side).
    lags = signal.correlation_lags(sci_edges.shape[1], slits_edges.shape[1], mode='same')
    lag0 = np.where(lags == 0)[0][0]
    # Search window: +/- maxlag, padded on either side so that a peak close to +/- maxlag can
    # still be detected and fitted (see below)
    pad = 5
    search = slice(max(lag0 - maxlag - pad, 0), min(lag0 + maxlag + pad + 1, lags.size))

    side_names = ['left', 'right']
    xcorr = [None, None]
    xcorr_all = None
    # The peak of the cross-correlation of each side, whether it was found
    # (within the search window), and whether it is beyond the search window
    side_flexure = np.zeros(2, dtype=float)
    measured = np.zeros(2, dtype=bool)
    side_beyond_maxlag = np.zeros(2, dtype=bool)
    # The fraction of the traced edge pixels of each side that are matched
    # (see spat_flexure_edge_match) at the peak of its cross-correlation
    side_match_frac = np.zeros(2, dtype=float)
    for i, side in enumerate([-1, 1]):
        template = slits_edges == side
        if not np.any(template):
            continue
        # NOTE: The cross-correlation counts coinciding edge pixels, so it is
        # rounded to remove the round-off errors of the FFT
        xcorr[i] = np.round(np.sum(signal.fftconvolve((sci_edges == side).astype(float),
                                                      np.fliplr(template.astype(float)),
                                                      mode='same', axes=1), axis=0))
        side_flexure[i], measured[i], side_beyond_maxlag[i] \
                = _spat_flexure_xcorr_peak(xcorr[i][search], lags[search], maxlag)
        if measured[i]:
            side_match_frac[i] = spat_flexure_edge_match(sci_edges, side * template.astype(int),
                                                         side_flexure[i])
    side_msg = ' and '.join([f'{side_names[i]}-edge ({side_flexure[i]:.3f} pixels, '
                             f'{100*side_match_frac[i]:.1f}% of the {side_names[i]}-edge pixels '
                             'matched)' for i in np.where(measured)[0]])
    # The biases of the left- and right-edge peaks are at most about a pixel
    # each (in opposite directions), so peaks that differ by more than this (in
    # pixels) are inconsistent
    max_side_diff = 2.5
    side_diff = side_flexure[1] - side_flexure[0] if np.all(measured) else 0.
    inconsistent = np.absolute(side_diff) > max_side_diff
    # If one of the sides is poorly detected (fewer than fallback_match_frac of
    # its traced edge pixels are matched at its peak), its peak is likely
    # spurious, and the cross-correlation of all edges is used instead.  If
    # both sides are clearly detected, neither peak is spurious: the edges of
    # the slits in the image are shifted in opposite directions relative to
    # the traced edges (i.e. the slits in the image are narrower or wider than
    # the traced slits), and the mean of the two peaks (the shift of the slit
    # centers) is used, as for consistent peaks.  The peak of the
    # cross-correlation of all edges would then follow whichever side has the
    # larger peak.
    use_all_edges = inconsistent and np.any(side_match_frac < fallback_match_frac)
    if inconsistent and not use_all_edges:
        log.warning(
            f'The peaks of the cross-correlations of the {side_msg} slit edges differ by more '
            f'than {max_side_diff} pixels.  Both sides are clearly detected (at least '
            f'{100*fallback_match_frac:.0f}% of their edge pixels are matched), so the slits in '
            f'the image are about {np.absolute(side_diff):.2f} pixels '
            f'{"narrower" if side_diff < 0 else "wider"} than the traced slits.  The '
            'detector-level spatial flexure is the mean of the two peaks (the shift of the slit '
            'centers).'
        )
    if use_all_edges:
        # Use the peak of the cross-correlation of all edges (left and right)
        # instead: matching left with right edges is penalised
        # NOTE: The cross-correlation counts coinciding edge pixels, so it is
        # rounded to remove the round-off errors of the FFT
        xcorr_all = np.round(np.sum(signal.fftconvolve(sci_edges.astype(float),
                                                       np.fliplr(slits_edges.astype(float)),
                                                       mode='same', axes=1), axis=0))
        all_flexure, all_found, all_beyond_maxlag \
                = _spat_flexure_xcorr_peak(xcorr_all[search], lags[search], maxlag)
        log.warning(
            f'The peaks of the cross-correlations of the {side_msg} slit edges differ by more '
            f'than {max_side_diff} pixels, and fewer than {100*fallback_match_frac:.0f}% of the '
            'edge pixels of at least one side are matched, so at least one of the peaks is '
            'spurious.  The detector-level spatial flexure is measured from the '
            'cross-correlation of all slit edges instead.'
        )
        # The peak(s) used for the detector-level flexure
        peaks = np.array([all_flexure]) if all_found else np.array([], dtype=float)
        beyond_maxlag = all_beyond_maxlag
    else:
        peaks = side_flexure[measured]
        beyond_maxlag = np.any(side_beyond_maxlag)
    peak_found = peaks.size > 0
    if peak_found:
        det_spat_flexure = round(float(np.mean(peaks)), 3)
        if not one_sided and not np.all(measured):
            log.warning(
                f'No peak was found in the cross-correlation of the '
                f'{side_names[int(np.where(~measured)[0][0])]} slit edges, so the detector-level '
                f'spatial flexure is measured from the {side_names[int(np.where(measured)[0][0])]} '
                'slit edges only, which can bias it by up to about a pixel.'
            )

    # Check that the slit edges have been detected in the image, using the
    # fraction of the traced slit-edge pixels that coincide with a detected
    # edge at the measured flexure.  If too few edges match (e.g. because the
    # slit edges are not visible in a faint exposure), the peak of the
    # cross-correlation is not reliable.
    edges_detected = True
    if peak_found:
        match_frac = spat_flexure_edge_match(sci_edges, slits_edges, det_spat_flexure)
        edges_detected = match_frac >= minfrac
    if not edges_detected:
        log.warning(
            f'Only {100*match_frac:.1f}% of the traced slit-edge pixels coincide with an edge '
            f'detected in the science/calibration image at the measured spatial flexure '
            f'({utils.format_float(det_spat_flexure, ".3f")} pixels).\nThe minimum is '
            f'{100*minfrac:.1f}% (set by the "spat_flexure_minfrac" parameter), so the slit '
            'edges are deemed to be undetected.\n'
            'Assuming there is NO SPATIAL FLEXURE.\nIf the slit edges are visible in this frame, '
            'consider either:\n'
            '  (1) decreasing the "spat_flexure_minfrac" parameter\n'
            '  (2) decreasing the "spat_flexure_sigdetect" parameter\n'
            '  (3) using the manual flexure correction'
        )
        total_flexure = np.zeros((slits.nslits, 2), dtype=float)
        det_measured = False
    elif not peak_found:
        reason = 'The peak of the x-correlation is beyond the search window (+/- maxlag)' \
                    if beyond_maxlag else 'No peak found in the x-correlation'
        log.warning(
            f'{reason} between the traced slits and the science/calibration image.\n'
            'Assuming there is NO GLOBAL SPATIAL FLEXURE.\nIf a flexure is expected, consider either changing:\n'
            '  (1) The maximum lag for the cross-correlation\n'
            '  (2) change the "spat_flexure_sigdetect" parameter\n'
            '  (3) Use the manual flexure correction\n'
            '  (4) set the "spat_flexure_method" to be "slit" or "edge"'
        )
        total_flexure = np.zeros((slits.nslits, 2), dtype=float)
        det_measured = False
    else:
        det_measured = True
        msg = 'Detector spatial flexure measured: ' \
              f'{utils.format_float(det_spat_flexure, ".3f")} pixels ' \
              f'({100*match_frac:.1f}% of the traced slit-edge pixels are matched)'
        if use_all_edges:
            msg += '; peak of the cross-correlation of all slit edges'
        elif np.all(measured):
            msg += f'; mean of the {side_msg} cross-correlation peaks'
        log.info(msg)

        # So far we have calculated the global flexure (method = detector)
        total_flexure = np.full((slits.nslits, 2), det_spat_flexure)

    if debug:
        # 1D plot of the cross-correlations
        plt.figure(figsize=(10, 6))
        plt.minorticks_on()
        plt.tick_params(axis='both', direction='in', top=True, right=True, which='both')
        # plot the cross-correlations but add a buffer of 20 pixels on each side
        pad = 20
        _sl = slice(max(lag0 - (maxlag+pad), 0), lag0 + (maxlag+pad))
        for i, color in enumerate(['C3', 'C1']):
            if xcorr[i] is not None:
                plt.plot(lags[_sl], xcorr[i][_sl], color=color, lw=1,
                         label=f'{side_names[i]} edges')
        if xcorr_all is not None:
            plt.plot(lags[_sl], xcorr_all[_sl], color='k', lw=1, label='all edges')
        plt.axvline(total_flexure[0, 0], color='k', linestyle='--', label=f'Measured average (detector) shift = {total_flexure[0, 0]:.1f} pixels')
        plt.axvline(maxlag, color='g', linestyle='--', label='Max lag')
        plt.axvline(-maxlag, color='g', linestyle='--')
        plt.xlabel('Lag (pixels)')
        plt.ylabel('Cross-correlation')
        plt.title('Spatial Flexure Cross-correlation')
        plt.legend()
        plt.tight_layout()
        plt.show()

    # If the slit edges were not detected, return now
    if not edges_detected:
        gpm = np.zeros((slits.nslits, 2), dtype=bool)
        return (total_flexure, gpm) if return_gpm else total_flexure

    # If we're only calculating the detector flexure, return now (unless the
    # traced edges are all on one side of the slits, for which the
    # detector-level flexure is biased)
    if method == "detector" and not one_sided:
        gpm = traced & det_measured
        return (total_flexure, gpm) if return_gpm else total_flexure

    # Set up the slits and image properties
    # NOTE: The global padding is removed, so that the edges are at the traced edges
    left, right, _ = slits.select_edges(initial=True, spat_flexure=total_flexure, pad=nopad)
    # The facing edges of the neighbouring slits (of all slits, since excluded
    # slits are also illuminated), so that their light is accounted for
    left_nbr, right_nbr = trace.facing_edges(left, right)
    edges, nbrs = [left, right], [left_nbr, right_nbr]
    mid = left.shape[0] // 2
    edge_pos = np.column_stack((left[mid], right[mid]))
    # The small correction to the flexure of each slit edge, and whether the
    # edge was refined (the correction is 0 for the edges that were not, or
    # could not be, refined)
    delta_flexure = np.zeros((slits.nslits, 2), dtype=float)
    refined = np.zeros((slits.nslits, 2), dtype=bool)

    if one_sided:
        # The traced edges are all on one side of the slits (e.g. a long slit
        # cut by the detector boundary), so the detector-level flexure is
        # biased.  Refine the traced edges, and assign the shift of the traced
        # edge of each slit to both of its edges.
        iside = int(np.where(ntraced > 0)[0][0])
        log.warning(
            f'All of the traced slit edges on this detector are {side_names[iside]} edges (the '
            f'{side_names[1-iside]} edges were inserted, e.g. at the detector boundary).  The '
            'detector-level spatial flexure is biased in this case, so the spatial flexure is '
            f'determined by refining the {side_names[iside]} edges, and each slit is assigned the '
            f'spatial flexure of its {side_names[iside]} edge.\nThe result is relative to the '
            'traced slit edges: unless they were refined to the steepest flux gradient '
            '(refine_edges = True in the [calibrations][[slitedges]] parameter block), it can be '
            'wrong by about a pixel.'
        )
        for slit_idx in np.where(traced[:, iside])[0]:
            delta_flexure[slit_idx, iside], refined[slit_idx, iside] = _refine_spat_flexure_edge(
                _sciimg, bpm, slits, slit_idx, edges[iside][:, slit_idx],
                nbrs[iside][:, slit_idx], side_names[iside], refine_max_rows
            )
        delta_flexure, rejected = reject_edge_spat_flexure_outliers(
            delta_flexure, edge_pos, gpm=refined, nsig=outlier_nsig, min_tol=outlier_min_tol
        )
        if np.any(rejected):
            log.warning(f'The spatial flexure of {np.sum(rejected)} refined slit edge(s) is '
                        'inconsistent with that of the other slit edges; these are assigned the '
                        'spatial flexure interpolated from the other slit edges.')
        delta = delta_flexure[:, iside]
        refined = refined[:, iside]
        if not np.any(refined):
            msg = f'None of the {side_names[iside]} slit edges could be refined, starting from ' \
                  'the detector-level spatial flexure ' \
                  f'({utils.format_float(total_flexure[0, 0], ".3f")} pixels).'
            if det_measured and match_frac >= fallback_match_frac:
                # The cross-correlation clearly detected the slit edges: use
                # the detector-level flexure
                log.warning(
                    f'{msg}\nHowever, {100*match_frac:.1f}% of the traced slit-edge pixels are '
                    'matched at the detector-level spatial flexure, so the slit edges are '
                    'visible.\nAdopting the detector-level spatial flexure for all slit edges, '
                    'although it is biased because the traced edges are all on one side of the '
                    'slits.'
                )
                gpm = traced.copy()
                return (total_flexure, gpm) if return_gpm else total_flexure
            log.warning(f'{msg}\nThe slit edges are deemed to be undetected.\nAssuming there is '
                        'NO SPATIAL FLEXURE.\nIf the slit edges are visible in this frame, '
                        'consider using the manual flexure correction.')
            total_flexure = np.zeros((slits.nslits, 2), dtype=float)
            gpm = np.zeros((slits.nslits, 2), dtype=bool)
            return (total_flexure, gpm) if return_gpm else total_flexure
        if not np.all(refined[traced[:, iside]]):
            log.warning(f'The spatial flexure could not be refined for '
                        f'{np.sum(~refined[traced[:, iside]])} slit edge(s); these are assigned '
                        'the median spatial flexure of the refined edges.')
        delta[np.logical_not(refined)] = np.median(delta[refined])
        total_flexure = total_flexure + delta[:, None]
        gpm = np.tile((refined & np.logical_not(rejected[:, iside]))[:, None], (1, 2))
        return (total_flexure, gpm) if return_gpm else total_flexure

    # Compute the small correction to the flexure for each slit edge
    log.info(f"Calculating the spatial flexure using the '{method}' method.")
    # Only refine the edges that are needed, and that were traced
    attempted = traced & np.array([method != 'rightedge', method != 'leftedge'])[None, :]
    for slit_idx, i in zip(*np.where(attempted)):
        delta_flexure[slit_idx, i], refined[slit_idx, i] = _refine_spat_flexure_edge(
            _sciimg, bpm, slits, slit_idx, edges[i][:, slit_idx], nbrs[i][:, slit_idx],
            side_names[i], refine_max_rows
        )
    # Check that the slit edges have been detected in the image: if too few of
    # the edges can be refined (i.e. no edge is found close to the edges
    # shifted by the detector-level flexure), the slit edges are not visible in
    # the image, or the detector-level flexure is spurious.
    nattempted = np.sum(attempted)
    nrefined = np.sum(refined & attempted)
    if nattempted > 0 and nrefined < min_refined_frac * nattempted:
        msg = (f'Only {nrefined} of the {nattempted} slit edges could be refined, starting from '
               'the detector-level spatial flexure '
               f'({utils.format_float(total_flexure[0, 0], ".3f")} pixels).\nAt least '
               f'{100*min_refined_frac:.0f}% are required.')
        if det_measured and match_frac >= fallback_match_frac:
            # The cross-correlation clearly detected the slit edges, which are
            # too faint to refine each edge: use the detector-level flexure
            log.warning(
                f'{msg}\nHowever, {100*match_frac:.1f}% of the traced slit-edge pixels are '
                'matched at the detector-level spatial flexure, so the slit edges are visible.\n'
                'Adopting the detector-level spatial flexure for all slit edges.'
            )
            gpm = traced.copy()
            return (total_flexure, gpm) if return_gpm else total_flexure
        log.warning(
            f'{msg}\nThe slit edges are deemed to be undetected.\nAssuming there is NO SPATIAL '
            'FLEXURE.\nIf the slit edges are visible in this frame, consider using the manual '
            'flexure correction.'
        )
        total_flexure = np.zeros((slits.nslits, 2), dtype=float)
        gpm = np.zeros((slits.nslits, 2), dtype=bool)
        return (total_flexure, gpm) if return_gpm else total_flexure

    # Reject the refined edges whose flexure is inconsistent with that of the
    # other edges on the same side of the slits (e.g. because an object or the
    # sky lines near the edge shift the refined position), and interpolate
    # their flexure from the remaining edges
    delta_flexure, rejected = reject_edge_spat_flexure_outliers(
        delta_flexure, edge_pos, gpm=refined, nsig=outlier_nsig, min_tol=outlier_min_tol
    )
    if np.any(rejected):
        log.warning(f'The spatial flexure of {np.sum(rejected)} refined slit edge(s) is '
                    'inconsistent with that of the other slit edges; these are assigned the '
                    'spatial flexure interpolated from the other slit edges.')
    # The slit edges where the spatial flexure was measured
    gpm = refined & np.logical_not(rejected)

    # The inserted edges are not visible in the image: assign them the spatial
    # flexure of the other edge of their slit
    for i in range(2):
        fill = inserted[:, i] & refined[:, 1-i]
        delta_flexure[fill, i] = delta_flexure[fill, 1-i]
        refined[fill, i] = True
        gpm[fill, i] = gpm[fill, 1-i]

    if method == "slit":
        # Use the average flexure of both edges as the flexure for the slit
        # (or the flexure of one edge, if only that edge could be refined)
        nref = np.sum(refined, axis=1)
        mean = np.sum(np.where(refined, delta_flexure, 0.), axis=1) / np.maximum(nref, 1)
        delta_flexure = mean[:, None].repeat(2, axis=1)
        refined = (nref > 0)[:, None].repeat(2, axis=1)
        gpm = np.any(gpm, axis=1)[:, None].repeat(2, axis=1)
    elif method == "leftedge":
        # Assign the left edge flexure to the right edge
        delta_flexure[:, 1] = delta_flexure[:, 0]
        refined[:, 1] = refined[:, 0]
        gpm[:, 1] = gpm[:, 0]
    elif method == "rightedge":
        # Assign the right edge flexure to the left edge
        delta_flexure[:, 0] = delta_flexure[:, 1]
        refined[:, 0] = refined[:, 1]
        gpm[:, 0] = gpm[:, 1]
    # Edges that could not be refined are assigned the detector level flexure
    if not np.all(refined):
        log.warning(f'The spatial flexure could not be refined for {np.sum(~refined)} slit '
                    'edge(s); these are assigned the detector level spatial flexure.')
    # Add the delta_flexure to the total_flexure
    total_flexure = total_flexure + np.where(refined, delta_flexure, 0.)
    return (total_flexure, gpm) if return_gpm else total_flexure


def _spat_flexure_xcorr_peak(xcorr, lags, maxlag):
    """
    Find the peak of a cross-correlation of the slit edges, for the spatial
    flexure.

    The peak is the centroid of the 5 lags around the maximum.  A peak beyond
    the search window (+/- ``maxlag``) is rejected, because the
    cross-correlation has then most likely failed (or the flexure exceeds
    ``maxlag``).

    Args:
        xcorr (:class:`numpy.ndarray`):
            The cross-correlation, within the search window (padded by a few
            lags on either side, so that a peak close to +/- ``maxlag`` can
            still be centroided).
        lags (:class:`numpy.ndarray`):
            The lags of ``xcorr``.
        maxlag (:obj:`int`):
            The maximum spatial flexure searched for.

    Returns:
        :obj:`tuple`: The (centroided) lag of the peak (0 if no peak was
        found), whether a peak was found within the search window, and whether
        the peak is beyond the search window.
    """
    imax = np.argmax(xcorr)
    if xcorr[imax] <= 0:
        return 0., False, False
    ww = slice(max(imax - 2, 0), min(imax + 3, xcorr.size))
    wgt = np.clip(xcorr[ww], 0, None)
    peak = np.sum(wgt * lags[ww]) / np.sum(wgt)
    if np.abs(lags[imax]) > maxlag or np.abs(peak) > maxlag:
        return 0., False, True
    return peak, True, False


def _refine_spat_flexure_edge(sciimg, bpm, slits, slit_idx, edge, neighbour, side, max_rows):
    """
    Refine a slit edge (shifted by the detector-level spatial flexure), using
    :func:`~pypeit.core.trace.refine_edge`.

    Only the spectral extent of the slit is used.

    Args:
        sciimg (:class:`numpy.ndarray`):
            The science (or calibration) image.
        bpm (:class:`numpy.ndarray`):
            Bad pixel mask (True = bad); can be None.
        slits (:class:`~pypeit.slittrace.SlitTraceSet`):
            The slits.
        slit_idx (:obj:`int`):
            The index of the slit.
        edge (:class:`numpy.ndarray`):
            The (shifted) edge, one position per spectral row.
        neighbour (:class:`numpy.ma.MaskedArray`):
            The facing edge of the neighbouring slit (masked if there is
            none); see :func:`~pypeit.core.trace.facing_edges`.
        side (:obj:`str`):
            ``'left'`` or ``'right'``.
        max_rows (:obj:`int`):
            Maximum number of spectral rows used to refine the edge.

    Returns:
        :obj:`tuple`: The shift of the edge (0 if it could not be refined),
        and whether the edge was refined.
    """
    spec = np.arange(sciimg.shape[0])
    rows = (spec >= slits.specmin[slit_idx]) & (spec <= slits.specmax[slit_idx])
    return trace.refine_edge(sciimg, bpm, edge, side, rows=rows, max_rows=max_rows,
                             neighbour=neighbour, return_success=True)


def reject_edge_spat_flexure_outliers(
    delta_spat_flexure, edge_pos, gpm=None, nsig=4., min_tol=0.25, min_edges=5, maxiter=10
):
    """
    Reject slit edges whose refined spatial flexure is inconsistent with that
    of the other slit edges, and interpolate their spatial flexure from the
    remaining edges.

    The spatial flexure varies smoothly across the detector, so, for the left
    and right edges of the slits separately, a straight line is fit to the
    spatial flexure as a function of the edge position, with iterative
    rejection.  An edge is rejected if the difference from the fit is larger
    than ``nsig`` times the robust standard deviation of the differences (from
    the median absolute deviation), or larger than ``min_tol`` pixels if that
    is larger.  The spatial flexure of a rejected edge is linearly
    interpolated from the nearest remaining edges on the same side of the
    slits (the value of the nearest edge is used beyond the outermost
    remaining edges).

    Args:
        delta_spat_flexure (`numpy.ndarray`_):
            The (refined) spatial flexure of each slit edge, with shape
            (nslits, 2), where the first (second) column provides the
            flexure of the left (right) edge of each slit.
        edge_pos (`numpy.ndarray`_):
            The spatial position of each slit edge (e.g. in the middle of the
            spectral range), with the same shape as ``delta_spat_flexure``.
        gpm (`numpy.ndarray`_, optional):
            Boolean array with the same shape as ``delta_spat_flexure``,
            which is True for the edges with a measured spatial flexure.  The
            other edges (e.g. edges that could not be refined) are ignored
            and returned as is.  If None, all edges are used.
        nsig (:obj:`float`, optional):
            Rejection threshold, in units of the robust standard deviation of
            the differences from the fit.
        min_tol (:obj:`float`, optional):
            Minimum rejection threshold, in pixels.
        min_edges (:obj:`int`, optional):
            Minimum number of edges (with a measured spatial flexure) on one
            side of the slits needed to reject outliers on that side.
        maxiter (:obj:`int`, optional):
            Maximum number of rejection iterations.

    Returns:
        :obj:`tuple`: A copy of ``delta_spat_flexure`` in which the rejected edges
        are assigned the interpolated spatial flexure, and a boolean array
        with the same shape, which is True for the rejected edges.
    """
    _delta = np.array(delta_spat_flexure, dtype=float)
    _gpm = np.ones(_delta.shape, dtype=bool) if gpm is None else np.asarray(gpm, dtype=bool)
    rejected = np.zeros(_delta.shape, dtype=bool)
    for ii in range(_delta.shape[1]):
        meas = np.where(_gpm[:, ii])[0]
        if meas.size < min_edges:
            continue
        pos, val = edge_pos[meas, ii], _delta[meas, ii]
        good = np.ones(meas.size, dtype=bool)
        for _ in range(maxiter):
            resid = val - np.polyval(np.polyfit(pos[good], val[good], 1), pos)
            mad = np.median(np.absolute(resid[good] - np.median(resid[good])))
            _good = np.absolute(resid) <= max(nsig * 1.4826 * mad, min_tol)
            if np.sum(_good) < min_edges or np.array_equal(_good, good):
                break
            good = _good
        if np.all(good):
            continue
        srt = np.argsort(pos[good])
        _delta[meas[~good], ii] = np.interp(pos[~good], pos[good][srt], val[good][srt])
        rejected[meas[~good], ii] = True
    return _delta, rejected



def fit_spat_flexure(spat_flexure, slit_cen, polyord, gpm=None, lower=3., upper=3.):
    """
    Fit the spatial flexure of the slit edges with a polynomial.

    The spatial flexure of the left and right edges is fit separately, as a
    function of the spatial position of the slits, with iterative rejection of
    outliers.

    Args:
        spat_flexure (`numpy.ndarray`_):
            The spatial flexure (in pixels) of the slit edges, with shape
            (nslits, 2); see :func:`spat_flexure_shift`.
        slit_cen (`numpy.ndarray`_):
            The spatial position of each slit (e.g. the slit center at the
            middle of the spectral range), with shape (nslits,).
        polyord (:obj:`int`):
            The order of the polynomial.
        gpm (`numpy.ndarray`_, optional):
            Boolean array with the same shape as ``spat_flexure``, which is
            True for the slit edges with a measured spatial flexure.  Only
            these edges are used in the fit.  If None, all edges are used.
        lower (:obj:`float`, optional):
            Lower rejection threshold, in units of the (robust) standard
            deviation of the residuals.
        upper (:obj:`float`, optional):
            Upper rejection threshold, in units of the (robust) standard
            deviation of the residuals.

    Returns:
        `numpy.ndarray`_: The fitted spatial flexure of all slit edges, with
        shape (nslits, 2).  If too few edges are available to fit the
        polynomial, the input values are returned for that edge.
    """
    _slit_cen = np.asarray(slit_cen, dtype=float)
    _gpm = np.ones(spat_flexure.shape, dtype=bool) if gpm is None else np.asarray(gpm, dtype=bool)
    fit_flexure = np.asarray(spat_flexure, dtype=float).copy()
    for ii, side in enumerate(['left', 'right']):
        use = _gpm[:, ii] & np.isfinite(fit_flexure[:, ii])
        if np.sum(use) <= polyord:
            log.warning(f'Too few {side} slit edges ({np.sum(use)}) to fit the spatial flexure '
                        f'with a polynomial of order {polyord}.  Using the measured values.')
            continue
        pypeitFit = fitting.robust_fit(_slit_cen[use], fit_flexure[use, ii], polyord,
                                       function='polynomial', minx=np.min(_slit_cen),
                                       maxx=np.max(_slit_cen), lower=lower, upper=upper,
                                       maxiter=10, use_mad=True, verbose=False)
        nrej = np.sum(np.logical_not(pypeitFit.bool_gpm))
        if nrej > 0:
            log.info(f'Rejected {nrej} {side} slit edge(s) when fitting the spatial flexure.')
        fit_flexure[:, ii] = pypeitFit.eval(_slit_cen)
    return fit_flexure


def spat_flexure_remap(img, slits, spat_flexure=None, src_slits=None, src_spat_flexure=None,
                       initial=True):
    """
    Remap an image from the slits of one frame to the slits of another frame,
    accounting for the spatial flexure of both frames.

    This is used to apply an image that was measured in one frame (e.g. the
    relative spectral illumination of a pixel flat, or a sky frame) to
    another frame (e.g. a science frame) with a different spatial flexure.
    Each pixel on a slit of the target frame is assigned the value of the
    source image at the same fractional position across the slit (in the same
    spectral row), using linear interpolation along the spatial direction.
    Since the wavelength tilts are evaluated at the same fractional slit
    position (see :func:`~pypeit.core.tracewave.fit2tilts_prepareSlit`), the
    remapped pixels sample the same wavelength in both frames.  The
    interpolation only uses source pixels on the same slit (the source value
    of the nearest pixel on the slit is used beyond the slit edges), so
    off-slit pixels never contribute.  Pixels that are not on a slit of the
    target frame keep the values of the input image.

    Args:
        img (`numpy.ndarray`_):
            The image to remap, defined in the source frame, with shape
            (nspec, nspat).
        slits (:class:`~pypeit.slittrace.SlitTraceSet`):
            The slits of the target frame.
        spat_flexure (`numpy.ndarray`_, optional):
            The spatial flexure of the target frame, with shape (nslits, 2);
            see :func:`spat_flexure_shift`.  If None, no flexure is assumed.
        src_slits (:class:`~pypeit.slittrace.SlitTraceSet`, optional):
            The slits of the source frame.  If None, the source frame has the
            same slits as the target frame.  The slits of the two frames are
            matched by their index, so both must have the same number of
            slits.
        src_spat_flexure (`numpy.ndarray`_, optional):
            The spatial flexure of the source frame, with shape (nslits, 2).
            If None, no flexure is assumed.
        initial (:obj:`bool`, optional):
            Use the initial slit edges (instead of the tweaked edges) of both
            frames.  See :func:`~pypeit.slittrace.SlitTraceSet.select_edges`.

    Returns:
        `numpy.ndarray`_: The remapped image, with the same shape as ``img``.
        If the slit edges of the two frames (including the spatial flexure)
        are identical, this is a copy of ``img``.

    Raises:
        PypeItError: Raised if the image shape does not match the slits, or if
            the number of slits of the two frames, or the shape of the spatial
            flexure arrays, are not consistent.
    """
    _src_slits = slits if src_slits is None else src_slits
    if img.shape != (slits.nspec, slits.nspat) \
            or img.shape != (_src_slits.nspec, _src_slits.nspat):
        raise PypeItError(f'The image shape {img.shape} does not match the slits.')
    if _src_slits.nslits != slits.nslits:
        raise PypeItError(f'Cannot remap an image between frames with different numbers of slits '
                          f'({_src_slits.nslits} and {slits.nslits}).')
    _flexure = np.zeros((slits.nslits, 2)) if spat_flexure is None \
                    else np.asarray(spat_flexure, dtype=float)
    _src_flexure = np.zeros((slits.nslits, 2)) if src_spat_flexure is None \
                    else np.asarray(src_spat_flexure, dtype=float)
    if _flexure.shape != (slits.nslits, 2) or _src_flexure.shape != (slits.nslits, 2):
        raise PypeItError(f'Spatial flexure shapes {_flexure.shape} and {_src_flexure.shape} '
                          f'should both be ({slits.nslits}, 2).')

    # The slit edges of both frames, including the global padding (as used to
    # construct the slit images)
    left, right, _ = slits.select_edges(initial=initial, spat_flexure=_flexure, pad=0)
    src_left, src_right, _ = _src_slits.select_edges(initial=initial, spat_flexure=_src_flexure,
                                                     pad=0)
    remap = img.copy()
    if np.array_equal(left, src_left) and np.array_equal(right, src_right):
        # Nothing to remap
        return remap

    # Image with the (0-based) slit index of each pixel in the target frame
    slitidx_img = slits.slit_img(pad=0, slitidx=np.arange(slits.nslits), initial=initial,
                                 spat_flexure=_flexure, use_spatial=False)
    for slit_idx in range(slits.nslits):
        spec, spat = np.where(slitidx_img == slit_idx)
        if spec.size == 0:
            continue
        # Fractional position of each pixel across the slit of the target frame
        width = right[spec, slit_idx] - left[spec, slit_idx]
        frac = (spat - left[spec, slit_idx]) / width
        # Position at the same fractional position in the source frame
        src_l, src_r = src_left[spec, slit_idx], src_right[spec, slit_idx]
        src_spat = src_l + frac * (src_r - src_l)
        # First and last pixels on the slit of the source frame (using the
        # same convention as SlitTraceSet.slit_img)
        lo = np.floor(src_l).astype(int) + 1
        hi = np.ceil(src_r).astype(int) - 1
        lo, hi = np.clip(lo, 0, img.shape[1] - 1), np.clip(hi, 0, img.shape[1] - 1)
        good = hi >= lo
        # Linear interpolation, limited to the pixels on the source slit
        i0 = np.floor(src_spat).astype(int)
        wgt = src_spat - i0
        i1 = np.clip(i0 + 1, lo, hi)
        i0 = np.clip(i0, lo, hi)
        remap[spec[good], spat[good]] = ((1 - wgt) * img[spec, i0] + wgt * img[spec, i1])[good]
    return remap


def spec_flexure_shift(obj_skyspec, sky_file=None, arx_skyspec=None, arx_fwhm_pix=None,
                    spec_fwhm_pix=None, mxshft=20, excess_shft="crash",
                    method="boxcar", minwave=None, maxwave=None):
    """ Calculate spectral flexure shift between object sky spectrum and archive sky spectrum

    Args:
        obj_skyspec (:class:`~pypeit.onespec.OneSpec`):
            Spectrum of the sky related to our object
        sky_file (:obj:`str`, optional):
            Name of the archival sky file. If equal to 'model', instead,
            a model sky spectrum will be generated using :func:`~pypeit.wavemodel.nearIR_modelsky`
            and the spectral resolution of obj_skyspec. If None, arx_skyspec and arx_fwhm_pix
            must be provided.
        arx_skyspec (:class:`~pypeit.onespec.OneSpec`, optional):
            Archived sky spectrum. If None, it will be loaded from the sky_file
            (sky_file must be provided).
        arx_fwhm_pix (:obj:`float`, optional):
            Spectral FWHM (in pixels) of the archived sky spectrum. If None, it will be
            calculated using sky_file (sky_file must be provided).
        spec_fwhm_pix (:obj:`float`, optional):
            Spectral FWHM (in pixels) of the sky spectrum related to our object/slit.
        mxshft (:obj:`int`, optional):
            Maximum allowed shift from flexure;  note there are cases that
            have been known to exceed even 30 pixels.
        excess_shft (:obj:`str`, optional):
            Behavior of the code when a measured flexure exceeds ``mxshft``.
            Options are "crash", "set_to_zero", and "continue", where
            "set_to_zero" sets the shift to zero and moves on, and
            "continue" simply uses the large flexure shift value.
        method (:obj:`str`, optional):
            Which method is used for the spectral flexure correction.
            Two methods are available: 'boxcar' and 'slitcen' (see spec_flexure_slit()).
            In this routine, 'method' is only passed to final dict.
        minwave (:obj:`float`, optional):
            Minimum wavelength to use for the correlation.  If ``None`` or less than
            the minumum wavelength of either ``obj_skyspec`` or ``arx_skyspec``,
            this has no effect.  Default is None.
        maxwave (:obj:`float`, optional):
            Maximum wavelength to use for the correlation.  If ``None`` or greater than
            the maximum wavelength of either ``obj_skyspec`` or ``arx_skyspec``,
            this has no effect.  Default is None.

    Returns:
        dict: Contains flexure info.  Keys are:

          - polyfit= fit to the cross-correlation
          - spec_flexure= best spectral flexure shift in pixels
          - subpix= subpixelation of input spectrum
          - corr= correlation function
          - sky_spec= object sky spectrum used (rebinned, etc.)
          - arx_spec= archived sky spectrum used
          - corr_cen= center of the correlation function
          - smooth= Degree of smoothing of input spectrum to match archive
    """
    # Check input mode
    if sky_file is None and arx_skyspec is None:
        raise PypeItError("sky_file or arx_skyspec must be provided")
    elif sky_file is not None and arx_skyspec is not None:
        log.warning("sky_file and arx_skyspec both provided. Using arx_skyspec.")
        sky_file = None

    # Arxiv sky spectrum
    if sky_file is not None:
        # Load arxiv sky spectrum
        log.info("Loading the arxiv sky spectrum and computing its spectral FWHM")
        arx_skyspec, arx_fwhm_pix = get_archive_spectrum(sky_file, obj_skyspec=obj_skyspec, spec_fwhm_pix=spec_fwhm_pix)
    elif arx_fwhm_pix is None:
        # get arxiv sky spectrum resolution (FWHM in pixels)
        log.info("Computing the spectral FWHM for the provided arxiv sky spectrum")
        arx_fwhm_pix = autoid.measure_fwhm(arx_skyspec.flux, sigdetect=4., fwhm=4.)
        if arx_fwhm_pix is None:
            raise PypeItError('Failed to measure the spectral FWHM of the archived sky spectrum. '
                       'Not enough sky lines detected. Provide a value using arx_fwhm_pix')

    # initialize smooth_fwhm_pix
    smooth_fwhm_pix = None
    # smooth to the same resolution as the object sky spectrum? Yes, if not using a model sky
    if sky_file != 'model':
        # get gaussian sigma (pixels) for smoothing
        smooth_fwhm_pix = get_fwhm_gauss_smooth(arx_skyspec, obj_skyspec, arx_fwhm_pix,
                                                spec_fwhm_pix=spec_fwhm_pix)

        if smooth_fwhm_pix is None:
            # smooth_fwhm_pix is None if spec_fwhm_pix<0, i.e., the wavelength calibration is bad
            log.warning('No spectral flexure correction could be computed for this slit/object')
            return None

        if smooth_fwhm_pix > 0:
            arx_skyspec = arx_skyspec.gauss_smooth(smooth_fwhm_pix)

    # Determine region of wavelength overlap
    minwave = 0 if minwave is None else minwave
    maxwave = np.inf if maxwave is None else maxwave
    min_wave = max(np.amin(arx_skyspec.wave), np.amin(obj_skyspec.wave), minwave)
    max_wave = min(np.amax(arx_skyspec.wave), np.amax(obj_skyspec.wave), maxwave)

    # Define wavelengths of overlapping spectra
    keep_idx = np.where((obj_skyspec.wave>=min_wave) &
                         (obj_skyspec.wave<=max_wave))[0]

    # Rebin both spectra onto overlapped wavelength range
    if len(keep_idx) <= 50:
        log.warning("Not enough overlap between sky spectra")
        return None

    # rebin onto object ALWAYS
    keep_wave = obj_skyspec.wave[keep_idx]
    arx_skyspec = arx_skyspec.rebin(keep_wave)
    obj_skyspec = obj_skyspec.rebin(keep_wave)

    # Deal with bad pixels
    log.debug("Need to mask bad pixels")
    # Trim edges (rebinning is junk there)
    arx_skyspec.flux[:2] = 0.
    arx_skyspec.flux[-2:] = 0.
    obj_skyspec.flux[:2] = 0.
    obj_skyspec.flux[-2:] = 0.

    # Set minimum to 0.  For bad rebinning and for pernicious extractions
#    obj_skyspec.flux[:] = np.maximum(obj_skyspec.flux[:], 0.)
#    arx_skyspec.flux[:] = np.maximum(arx_skyspec.flux[:], 0.)
    obj_skyspec.flux = np.clip(obj_skyspec.flux, a_min=0., a_max=None)
    arx_skyspec.flux = np.clip(arx_skyspec.flux, a_min=0., a_max=None)

    # clip too large values (>90%) only in obj_skyspec (assuming arx_skyspec is being vetted before)
    # this is used ony for the cross-correlation
    obj_skyspec_flux = obj_skyspec.flux
    _lower, _upper = get_percentile_clipping(obj_skyspec_flux, percent=90.0)
    obj_skyspec_flux = np.clip(obj_skyspec_flux, _lower, _upper)

    # Normalize spectra to unit average sky count
    norm = np.sum(obj_skyspec_flux)/obj_skyspec.npix
    norm2 = np.sum(arx_skyspec.flux)/arx_skyspec.npix
    if norm <= 0:
        log.warning("Bad normalization of object in spectral flexure algorithm")
        log.warning("Will try the median")
        norm = np.median(obj_skyspec_flux)
        if norm <= 0:
            log.warning("Improper sky spectrum for spectral flexure calculation.  Is it too faint??")
            return None
    if norm2 <= 0:
        log.warning('Bad normalization of archive in spectral flexure. You are probably using wavelengths '
                  'well beyond the archive.')
        return None
    obj_skyspec_flux = obj_skyspec_flux / norm
    arx_skyspec.flux = arx_skyspec.flux / norm2

    # Subtract continuum and apply a ceiling to the spectra
    percent_ceil = 50.
    # obj_skyspec
    _, obj_ampl, _, _, _, _, obj_sky_flux, _ = arc.detect_lines(obj_skyspec_flux, sigdetect=5.0)
    if obj_ampl.size > 0:
        obj_lower, obj_upper = get_percentile_clipping(obj_ampl, percent=percent_ceil)
        obj_sky_flux = np.clip(obj_sky_flux, obj_lower, obj_upper)

    # arx_skyspec
    _, arx_ampl, _, _, _, _, arx_sky_flux, _ = arc.detect_lines(arx_skyspec.flux, sigdetect=5.0)
    if arx_ampl.size > 0:
        arx_lower, arx_upper = get_percentile_clipping(arx_ampl, percent=percent_ceil)
        arx_sky_flux = np.clip(arx_sky_flux, arx_lower, arx_upper)
    #
    # # Consider sharpness filtering (e.g. LowRedux)
    # log.debug("Consider taking median first [5 pixel]")

    # Cross correlation of spectra
    corr = np.correlate(arx_sky_flux, obj_sky_flux, "same")

    # Create array around the max of the correlation function for fitting for subpixel max
    # Restrict to pixels within maxshift of zero lag
    lag0 = corr.size//2
    max_corr = np.argmax(corr[lag0-mxshft:lag0+mxshft]) + lag0-mxshft
    subpix_grid = np.linspace(max_corr-3., max_corr+3., 7)

    # Fit a 2-degree polynomial to peak of correlation function. JFH added this if/else to not crash for bad slits
    if np.any(np.isfinite(corr[subpix_grid.astype(int)])):
        fit = fitting.PypeItFit(xval=subpix_grid, yval=corr[subpix_grid.astype(int)],
                                func='polynomial', order=np.atleast_1d(2))
        fit.fit()
        max_fit = -0.5 * fit.fitc[1] / fit.fitc[2]

        spec_flexure = float(max_fit) - lag0
        # Deal with the case of spectral flexure shifts greater than ``mxshft``
        # We need to compare the absolute value of shift to ``mxshft``, since spec_flexure can be
        # positive or negative, while ``mxshft`` is generally only positive
        # We use the int of abs(spec_flexure) to avoid to trigger the error/warning for differences <1pixel
        # TODO :: I'm not convinced that we need int here...
        if int(abs(spec_flexure)) > mxshft:
            log.warning(f"Computed spectral flexure shift {spec_flexure:.1f} pix is "
                      f"larger than specified maximum {mxshft} pix.")

            if excess_shft == "crash":
                raise PypeItError(
                    "Spectral flexure compensation failed for one of your\n"
                    "objects.  Either adjust the \"spec_maxshift\"\n"
                    "FlexurePar Keyword, or see the flexure documentation\n"
                    "for information on how to bypass this error using the\n"
                    "\"excessive_shift\" keyword.\n"
                    "https://pypeit.readthedocs.io/en/release/flexure.html"
                )

            elif excess_shft == "set_to_zero":
                log.warning("Flexure compensation failed for one of your objects.")
                log.warning("Setting the flexure correction to 0 pixels.")
                # Return the usual dictionary, but with a spec_flexure == 0
                spec_flexure = 0.0

            elif excess_shft == "continue":
                log.warning("Applying a spectral flexure shift that is larger than specified max!")

            elif excess_shft == "use_median":
                log.warning("Will try to use a spectral flexure shift from other slit/object. "
                          "If not available, a spectral flexure correction will not be applied.")
                return None

            else:
                raise PypeItError(f"FlexurePar Keyword excessive_shift = \"{excess_shft}\" "
                           "not recognized.")
        log.info(f"Spectral flexure correction of {spec_flexure:.3f} pixels")

    else:
        fit = fitting.PypeItFit(xval=subpix_grid, yval=0.0*subpix_grid,
                                func='polynomial', order=np.atleast_1d(2))
        fit.fit()
        log.warning('Spectral flexure compensation failed for one of your objects')
        return None

    return dict(polyfit=fit, spec_flexure=spec_flexure, subpix=subpix_grid,
                corr=corr[subpix_grid.astype(int)], sky_spec=obj_skyspec, arx_spec=arx_skyspec,
                corr_cen=lag0, smooth=smooth_fwhm_pix, method=method)


def get_percentile_clipping(arr, percent=90.0):
    """
    Get the values for clipping based on a percentile

    Args:
        arr (`numpy.ndarray`_):
            Array to clip.
        percent (:obj:`float`):
            Percentile to clip at. Default is 90.0

    Returns:
        :obj:`float`: Lower value for clipping
        :obj:`float`: Upper value for clipping
    """
    lower = np.percentile(arr[arr < 0.0], percent) if np.any(arr < 0.0) else 0.0
    upper = np.percentile(arr[arr >= 0.0], percent) if np.any(arr >= 0.0) else 0.0
    return lower, upper


def get_fwhm_gauss_smooth(arx_skyspec, obj_skyspec, arx_fwhm_pix, spec_fwhm_pix=None):
    """

    Args:
        arx_skyspec (:class:`~pypeit.onespec.OneSpec`):
            Archived sky spectrum.
        obj_skyspec (:class:`~pypeit.onespec.OneSpec`):
            Sky spectrum associated with the science target.
        arx_fwhm_pix (:obj:`float`):
            Spectral FWHM (in pixels) of the archived sky spectrum.
        spec_fwhm_pix (:obj:`float`, optional):
            Spectral FWHM (in pixels) of the sky spectrum related to our object.

    Returns:
        :obj:`float`: FWHM of the smoothing Gaussian in pixels.
    """
    # determine object spectral FWHM (in Angstrom) using obj_skyspec
    # if spec_fwhm_pix (typically from wave calibration) is None
    if spec_fwhm_pix is None:
        # pixels
        spec_fwhm_pix = autoid.measure_fwhm(obj_skyspec.flux, sigdetect=4., fwhm=4.)
        log.info('Measuring spectral FWHM using the boxcar extracted sky spectrum.')
        if spec_fwhm_pix is None:
            log.warning('Failed to measure the spectral FWHM using the boxcar extracted sky spectrum. '
                      'Not enough sky lines detected.')
            return None
    # object sky spectral dispersion (Angstrom/pixel)
    obj_disp = np.median(np.diff(obj_skyspec.wave))
    # Angstrom
    spec_fwhm = spec_fwhm_pix * obj_disp

    # determine arxiv sky spectral FWHM (in Angstrom)
    # arxiv sky spectral dispersion (Angstrom/pixel)
    arx_disp = np.median(np.diff(arx_skyspec.wave))
    arx_fwhm = arx_fwhm_pix * arx_disp

    log.info(f"Resolution (FWHM) of Archive={arx_fwhm:.2f} Ang and Observation={spec_fwhm:.2f} Ang")

    if spec_fwhm <= 0:
        log.warning('Negative spectral FWHM, likely due to a bad wavelength calibration.')
        return None

    # Determine fwhm of the smoothing gaussian
    # object sky spectral fwhm (Angstrom)
    obj_med_fwhm2 = np.power(spec_fwhm, 2)
    # arxiv sky spectral fwhm (Angstrom)
    arx_med_fwhm2 = np.power(arx_fwhm, 2)

    if obj_med_fwhm2 >= arx_med_fwhm2:
        smooth_fwhm = np.sqrt(obj_med_fwhm2-arx_med_fwhm2)  # Ang
        smooth_fwhm_pix = smooth_fwhm / arx_disp
    else:
        log.warning("Prefer archival sky spectrum to have higher resolution")
        smooth_fwhm_pix = 0.
        log.warning("New Sky has higher resolution than Archive.  Not smoothing")

    return smooth_fwhm_pix


def spec_flexure_interp(spec_flexure, wave):
    """
    Perform interpolation on wave given a shift in pixels

    Args:
        spec_flexure (float):
            Spectral flexure shift in pixels
        wave (`numpy.ndarray`_):
            extracted wave of size nspec
    Returns:
        `numpy.ndarray`_: Wavelength scale corrected for spectral flexure

    """
    npix = wave.size
    x = np.linspace(0., 1., npix)
    f = interpolate.interp1d(x, wave, bounds_error=False, fill_value="extrapolate")
    return f(x + spec_flexure / (npix - 1))


def spec_flex_shift_global(slit_specs, islit, sky_file, empty_flex_dict,
                           return_later_slits, flex_list, keys_to_update, spec_fwhm_pix=None,
                           mxshft=20, excess_shft="crash", method='slitcen', minwave=None, maxwave=None):
    """ Calculate spectral flexure shifts using the sky spectrum extracted at the center of the slit

    Args:
        slit_specs (:obj:`list`):
            A list of :class:`~pypeit.onespec.OneSpec` objects
            The spectra stored in
            this list are sky spectra, extracted from the center of each slit.
        islit (:obj:`int`):
            Index of the slit where the sky spectrum related to our object is.
        sky_file (`str`):
            Name of the archival sky file. If equal to 'model', instead,
            a model sky spectrum will be generated using :func:`~pypeit.wavemodel.nearIR_modelsky`
            and the spectral resolution of each spectrum from slit_specs.
        empty_flex_dict (:obj:`dict`):
            Empty dictionary to be filled with flexure results.
        return_later_slits (:obj:`list`):
            List of slit indexes that failed the shift calculation and we want to come back
            to assign a value from a different slit.
        flex_list (:obj:`list`):
            A list of :obj:`dict` objects containing flexure results of each slit.
        keys_to_update (:obj:`list`):
            List of flexure dictionary keys that we need to update.
        spec_fwhm_pix (:obj:`float`, optional):
            Spectral FWHM (in pixels) of the sky spectrum related to our object.
        mxshft (:obj:`int`, optional):
            Maximum allowed shift from flexure. Passed to spec_flex_shift().
        excess_shft (:obj:`str`, optional):
            Behavior of the code when a measured flexure exceeds ``mxshft``.
            Passed to spec_flex_shift()
        method (:obj:`str`, optional):
            Which method is used for the spectral flexure correction.
            Two methods are available: 'boxcar' and 'slitcen' (see spec_flexure_slit()).
            Passed to spec_flex_shift().
        minwave (:obj:`float`, optional):
            Minimum wavelength to use for the correlation.  If ``None`` or less than
            the minumum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.
        maxwave (:obj:`float`, optional):
            Maximum wavelength to use for the correlation.  If ``None`` or greater than
            the maximum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.

    Returns:
        :obj:`list`: A list of :obj:`dict` objects containing flexure
        results of each slit. This is filled with a basically empty
        dict if the shift calculation failed for the relevant slit.

    """

    # Reset the flexure dictionary
    flex_dict = copy.deepcopy(empty_flex_dict)

    # Calculate the shift
    fdict = spec_flexure_shift(slit_specs[islit], sky_file=sky_file, mxshft=mxshft, excess_shft=excess_shft,
                               spec_fwhm_pix=spec_fwhm_pix, method=method, minwave=minwave, maxwave=maxwave)

    # Was it successful?
    if fdict is not None:
        # Update dict
        for key in keys_to_update[:-1]:
            flex_dict[key].append(fdict[key])
        # Interpolate
        sky_wave_new = spec_flexure_interp(fdict['spec_flexure'], slit_specs[islit].wave)
        flex_dict['sky_spec'].append(onespec.OneSpec(sky_wave_new, None, slit_specs[islit].flux))
    else:
        # No success, come back to it later
        return_later_slits.append(islit)
        log.warning("Spectral flexure shift calculation failed for this slit.")
        log.info("Will come back to this slit to attempt "
                  "to use saved estimates from other slits")

    # Append flex_dict, which will be an empty dictionary if the flexure failed for the all the slits
    flex_list.append(flex_dict.copy())
    return flex_list


def spec_flex_shift_local(slits, slitord, specobjs, islit, sky_file, empty_flex_dict,
                          return_later_slits, flex_list, keys_to_update, spec_fwhm_pix=None, mxshft=20,
                          excess_shft="crash", method='boxcar', minwave=None, maxwave=None):
    """ Calculate spectral flexure shifts using the sky spectrum boxcar-extracted at the location of the detected objects

    Args:
        slits (:class:`~pypeit.slittrace.SlitTraceSet`):
            Slit trace set.
        slitord (`numpy.ndarray`_):
            Array of slit/order numbers.
        specobjs (:class:`~pypeit.specobjs.SpecObjs`, optional):
            Spectral extractions.
        islit (:obj:`int`):
            Index of the slit where the sky spectrum related to our object is.
        sky_file (`str`):
            Name of the archival sky file. If equal to 'model', instead,
            a model sky spectrum will be generated using :func:`~pypeit.wavemodel.nearIR_modelsky`
            and the spectral resolution of each spectrum in specobjs.
        empty_flex_dict (:obj:`dict`):
            Empty dictionary to be filled with flexure results.
        return_later_slits (:obj:`list`):
            List of slit indexes that failed the shift calculation and we want to come back
            to assign a value from a different slit.
        flex_list (:obj:`list`):
            A list of :obj:`dict` objects containing flexure results of each slit.
        keys_to_update (:obj:`list`):
            List of flexure dictionary keys that we need to update.
        spec_fwhm_pix (:obj:`float`, optional):
            Spectral FWHM (in pixels) of the sky spectrum related to our object.
        mxshft (:obj:`int`, optional):
            Maximum allowed shift from flexure. Passed to spec_flex_shift().
        excess_shft (:obj:`str`, optional):
            Behavior of the code when a measured flexure exceeds ``mxshft``.
            Passed to spec_flex_shift()
        method (:obj:`str`, optional):
            Which method is used for the spectral flexure correction.
            Two methods are available: 'boxcar' and 'slitcen' (see spec_flexure_slit()).
            Passed to spec_flex_shift().
        minwave (:obj:`float`, optional):
            Minimum wavelength to use for the correlation.  If ``None`` or less than
            the minumum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.
        maxwave (:obj:`float`, optional):
            Maximum wavelength to use for the correlation.  If ``None`` or greater than
            the maximum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.

    Returns:
        :obj:`list`: A list of :obj:`dict` objects containing flexure
        results of each slit. This is filled with a basically empty
        dict if the spectral flexure calculation failed for the relevant slit.
    """

    # Reset the flexure dictionary
    flex_dict = copy.deepcopy(empty_flex_dict)

    # get objects in this slit
    i_slitord = slitord[islit]
    indx = specobjs.slitorder_indices(i_slitord)
    this_specobjs = specobjs[indx]

    # if no objects in this slit, append an empty dict
    if len(this_specobjs) == 0:
        log.info('No object extracted in this slit.')
        flex_list.append(empty_flex_dict.copy())
        return flex_list

    # Objects in this slit that failed and we want to come back to
    # to assign values from other objects in the same slit (if available)
    return_later_sobjs = []
    # Loop through objects
    for ss, sobj in enumerate(this_specobjs):
        if sobj is None or sobj['BOX_WAVE'] is None:  # Nothing extracted; only the trace exists
            log.info(f'Object # {ss} was not extracted.')
            # Update dict
            for key in keys_to_update:
                # append None
                flex_dict[key].append(None)
            continue
        log.info(f"Working on spectral flexure for object # {ss} in slit {slits.spat_id[islit]}")

        # get 1D spectrum for this object
        obj_sky = onespec.OneSpec(
            sobj.BOX_WAVE[sobj.BOX_MASK], None, sobj.BOX_COUNTS_SKY[sobj.BOX_MASK]
        )

        # Calculate the spectral flexure shift
        fdict = spec_flexure_shift(obj_sky, sky_file=sky_file, mxshft=mxshft, excess_shft=excess_shft,
                                   spec_fwhm_pix=spec_fwhm_pix, method=method, minwave=minwave, maxwave=maxwave)

        if fdict is not None:
            # Update dict
            for key in keys_to_update:
                flex_dict[key].append(fdict[key])
        else:
            # No success, come back to it later
            return_later_sobjs.append(ss)
            log.warning("Spectral flexure shift calculation failed for this spectrum.")
            log.info("Will come back to this spectrum to attempt "
                      "to use saved estimates from other slits/objects")

    # Check if we need to go back
    if (len(return_later_sobjs) > 0) and (len(flex_dict['spec_flexure']) > 0):
        log.warning(f'Spectral flexure shift calculation failed for {len(return_later_sobjs)} '
                  f'object(s) in slit {slits.spat_id[islit]}')
        # get the median spectral flexure shift among all objects in this slit
        idx_med_shift = np.where(flex_dict['spec_flexure'] == np.percentile(flex_dict['spec_flexure'], 50,
                                                                     method='nearest'))[0][0]
        log.info(f"Median value of the measured spectral flexure shifts in this slit, equal to "
                  f"{flex_dict['spec_flexure'][idx_med_shift]:.3f} pixels, will be used")

        # assign the median spectral flexure shift to the failed objects
        for obj_idx in return_later_sobjs:
            # Update dict
            for key in keys_to_update[:-1]:
                # insert the median value at the location of the object that failed the calculation
                flex_dict[key].insert(obj_idx, flex_dict[key][idx_med_shift])
            # Interpolate
            sky_wave_new = spec_flexure_interp(flex_dict['spec_flexure'][obj_idx], this_specobjs[obj_idx].BOX_WAVE)
            flex_dict['sky_spec'].insert(
                obj_idx,
                onespec.OneSpec(sky_wave_new, None, this_specobjs[obj_idx].BOX_COUNTS_SKY)
            )

    # if flexure failed for every object in this slit, save for later to use value from other slits
    elif (len(return_later_sobjs) > 0) and (len(flex_dict['spec_flexure']) == 0):
        return_later_slits.append(islit)

    # Append flex_dict, which will be an empty dictionary if the flexure failed for the whole slit
    flex_list.append(flex_dict.copy())

    return flex_list


def spec_flexure_slit(slits, slitord, slit_bpm, sky_file, method="boxcar", specobjs=None,
                      slit_specs=None, wv_calib=None, mxshft=None, excess_shft="crash",
                      minwave=None, maxwave=None):
    """Calculate the spectral flexure for every slit (global) or object (local)

    Args:
        slits (:class:`~pypeit.slittrace.SlitTraceSet`):
            Slit trace set
        slitord (`numpy.ndarray`_):
            Array of slit/order numbers
        slit_bpm (`numpy.ndarray`_):
            True = masked slit
        sky_file (:obj:`str`):
            Name of the archival sky file. If equal to 'model', instead,
            a model sky spectrum will be generated using :func:`~pypeit.wavemodel.nearIR_modelsky`
            and the spectral resolution of each spectrum that we want to correct for flexure.
        method (:obj:`str`, optional):
            Two methods are available:
                - 'boxcar': Recommended for object extractions. This
                  method uses the boxcar extracted sky and wavelength
                  spectra from the input specobjs
                - 'slitcen': Recommended when no objects are being
                  extracted. This method uses a spectrum (stored in
                  slitspecs) that is extracted from the center of
                  each slit.
        specobjs (:class:`~pypeit.specobjs.SpecObjs`, optional):
            Spectral extractions
        slit_specs (:obj:`list`, optional):
            A list of :class:`~pypeit.onespec.OneSpec`, one for each slit. The
            spectra stored in this list are sky spectra, extracted from the
            center of each slit.  This is only used if ``method='slitcen'``.
        wv_calib (:class:`pypeit.wavecalib.WaveCalib`):
            Wavelength calibration object
        mxshft (:obj:`int`, optional):
            Maximum allowed shift from flexure. Passed to spec_flex_shift().
        excess_shft (:obj:`str`, optional):
            Behavior of the code when a measured flexure exceeds ``mxshft``.
            Passed to spec_flex_shift()
        minwave (:obj:`float`, optional):
            Minimum wavelength to use for the correlation.  If ``None`` or less than
            the minumum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.
        maxwave (:obj:`float`, optional):
            Maximum wavelength to use for the correlation.  If ``None`` or greater than
            the maximum wavelength of either this sky or ``sky_spectrum``,
            this has no effect.  Default is None.

    Returns:
        :obj:`list`: A list of :obj:`dict` objects containing flexure
        results of each slit. This is filled with a basically empty
        dict if the slit is skipped.
    """
    log.debug("Consider doing 2 passes in flexure as in LowRedux")

    # Determine the method
    slit_cen = True if (specobjs is None) or (method == "slitcen") else False

    # Initialise the flexure list for each slit
    flex_list = []

    # initiate list of slits to come back to if flexure calculation failed
    return_later_slits = []

    # empty dict
    empty_flex_dict = dict(polyfit=[], spec_flexure=[], subpix=[], corr=[],
                           corr_cen=[], spec_file=sky_file, smooth=[],
                           arx_spec=[], sky_spec=[], method=[])

    # flex dict keys that we need to update through the routine
    keys_to_update = ['polyfit', 'spec_flexure', 'subpix', 'corr', 'corr_cen',
                      'smooth', 'method', 'arx_spec', 'sky_spec']

    # Loop over slits
    # good slits
    gdslits = np.where(np.logical_not(slit_bpm))[0]

    for islit in range(slits.nslits):
        log.info(f"Working on spectral flexure of slit: {slits.spat_id[islit]}")

        # If no objects on this slit append an empty dictionary
        if islit not in gdslits:
            flex_list.append(empty_flex_dict.copy())
            continue

        # get spectral FWHM (in pixels) if available
        spec_fwhm_pix = None
        if wv_calib is not None:
            # Allow for wavelength failures
            if wv_calib.fwhm_map is not None:
                # Evaluate the spectral FWHM at the centre of the slit (in both the spectral and spatial directions)
                spec_fwhm_pix = wv_calib.fwhm_map[islit].eval(slits.nspec/2, 0.5)

        if slit_cen:
            # global flexure
            flex_list = spec_flex_shift_global(slit_specs, islit, sky_file, empty_flex_dict,
                                               return_later_slits, flex_list, keys_to_update,
                                               spec_fwhm_pix=spec_fwhm_pix, mxshft=mxshft, excess_shft=excess_shft,
                                               minwave=minwave, maxwave=maxwave)
        else:
            # local flexure
            flex_list = spec_flex_shift_local(slits, slitord, specobjs, islit, sky_file,
                                              empty_flex_dict, return_later_slits, flex_list, keys_to_update,
                                              spec_fwhm_pix=spec_fwhm_pix, mxshft=mxshft, excess_shft=excess_shft,
                                               minwave=minwave, maxwave=maxwave)

    # Check if we need to go back to some failed slits
    if len(return_later_slits) > 0:
        log.warning(f'Spectral flexure shift calculation failed for {len(return_later_slits)} slits')
        # take the median value to deal with the cases when there are more than one spectral flexure shift per slit
        # (e.g., local spectral flexure).
        saved_shifts = np.array([np.percentile(flex['spec_flexure'], 50, method='nearest')
                                 if len(flex['spec_flexure']) > 0 else None for flex in flex_list])
        if np.all(saved_shifts == None):
            # If all the elements in saved_shifts are None means that there are no saved shifts available
            log.warning(f'No previously saved spectral flexure shift estimates available. '
                      f'Spectral flexure corrections cannot be performed.')
            for islit in range(slits.nslits):
                # we append an empty dictionary
                flex_list.append(empty_flex_dict.copy())
        else:
            # get the median shift value among all slit
            med_shift = np.percentile(saved_shifts[saved_shifts!= None], 50, method='nearest')
            # in which slit the median is?
            islit_med_shift = np.where(saved_shifts == med_shift)[0][0]
            log.info(f"Median value of all the measured flexure shifts, equal to "
                      f"{saved_shifts[islit_med_shift]:.3f} pixels, will be used")

            # global flexure
            if slit_cen:
                # get the dict where the med shift is
                fdict = flex_list[islit_med_shift].copy()

                # assign fdict to the failed slits
                for sidx in return_later_slits:
                    # Reset the dict
                    flex_dict = copy.deepcopy(empty_flex_dict)
                    # Update dict
                    for key in keys_to_update[:-1]:
                        flex_dict[key].append(fdict[key][0])
                    # Interpolate
                    sky_wave_new = spec_flexure_interp(fdict['spec_flexure'][0], slit_specs[sidx].wave)
                    flex_dict['sky_spec'].append(
                        onespec.OneSpec(sky_wave_new, None, slit_specs[sidx].flux)
                    )

                    # insert flex_dict in flex_list at the location of the slit that failed the calculation
                    flex_list[sidx] = flex_dict
            # local flexure
            else:
                # get the dict where the med shift is
                idx_med_shift = np.where(flex_list[islit_med_shift]['spec_flexure'] == med_shift)[0][0]
                fdict = copy.deepcopy(empty_flex_dict)
                for key in keys_to_update[:-1]:
                    fdict[key].append(flex_list[islit_med_shift][key][idx_med_shift])

                # assign fdict to the failed object
                for sidx in return_later_slits:
                    # get objects in this slit
                    i_slitord = slitord[sidx]
                    indx = specobjs.slitorder_indices(i_slitord)

                    for i in range(len(specobjs[indx])):
                        # Reset the dict
                        flex_dict = copy.deepcopy(empty_flex_dict)
                        # Update dict
                        for key in keys_to_update[:-1]:
                            flex_dict[key].append(fdict[key][0])
                        # Interpolate
                        sky_wave_new = spec_flexure_interp(fdict['spec_flexure'][0], specobjs[indx][i].BOX_WAVE)
                        flex_dict['sky_spec'].append(
                            onespec.OneSpec(sky_wave_new, None, specobjs[indx][i].BOX_COUNTS_SKY)
                        )
                        # insert flex_dict in flex_list at the location of the slit that failed the calculation
                        flex_list[sidx] = flex_dict
    return flex_list


def spec_flexure_slit_global(sciImg, waveimg, global_sky, par, slits, slitmask,
                             trace_spat, gd_slits, wv_calib, pypeline, det):
    """Calculate the spectral flexure for every slit

    Args:
        sciImg  (:class:`~pypeit.images.pypeitimage.PypeItImage`):
            Science image.
        waveimg (`numpy.ndarray`_):
            Wavelength image - shape (nspec, nspat)
        global_sky (`numpy.ndarray`_):
            2D array of the global_sky fit - shape (nspec, nspat)
        par (:class:`~pypeit.par.pypeitpar.PypeItPar`):
            Parameters of the reduction.
        slits (:class:`~pypeit.slittrace.SlitTraceSet`):
            Slit trace set
        slitmask (`numpy.ndarray`_):
            An image with the slit index identified for each pixel (returned from slittrace.slit_img).
        trace_spat (`numpy.ndarray`_):
            Spatial pixel values (usually the center of each slit) where the sky spectrum will be extracted.
            The shape of this array should be (nspec, nslits)
        gd_slits (`numpy.ndarray`_):
            True = good slit
        wv_calib (:class:`pypeit.wavecalib.WaveCalib`):
            Wavelength calibration
        pypeline (:obj:`str`):
            Name of the ``PypeIt`` pipeline method.  Allowed options are
            MultiSlit, Echelle, or IFU.
        det (:obj:`str`):
            The name of the detector or mosaic from which the spectrum will be
            extracted.  For example, DET01.

    Returns:
        :obj:`list`: A list of :obj:`dict` objects containing flexure
        results of each slit. This is filled with a basically empty
        dict if the slit is skipped.
    """
    slit_specs = []
    # Boxcar radius in binned pixels: boxcar_radius is in arcsec, and the
    # platescale is in arcsec per unbinned pixel
    _, binspat = parse.parse_binning(sciImg.detector.binning)
    binned_platescale = sciImg.detector.platescale * binspat
    box_radius = par['reduce']['extraction']['boxcar_radius'] / binned_platescale

    for ss in range(slits.nslits):
        if not gd_slits[ss]:
            slit_specs.append(None)
            continue
        thismask = (slitmask == slits.spat_id[ss])
        inmask = sciImg.select_flag(invert=True) & thismask
        # Pack
        slit_specs.append(get_sky_spectrum(sciImg.image, sciImg.ivar, waveimg, inmask, global_sky,
                                           box_radius, trace_spat[:, ss], pypeline, det))

    # Measure flexure
    flex_list = spec_flexure_slit(slits, slits.slitord_id, np.logical_not(gd_slits),
                                  par['flexure']['spectrum'],
                                  method=par['flexure']['spec_method'],
                                  mxshft=par['flexure']['spec_maxshift'],
                                  excess_shft=par['flexure']['excessive_shift'],
                                  specobjs=None, slit_specs=slit_specs, wv_calib=wv_calib,
                                  minwave=par['flexure']['minwave'],
                                  maxwave=par['flexure']['maxwave'])
    return flex_list


def get_archive_spectrum(sky_file, obj_skyspec=None, spec_fwhm_pix=None):
    """
    Load an archival sky spectrum

    Parameters
    ----------
    sky_file : :obj:`str`
        Name of the archival sky file. If equal to 'model', instead, a model sky
        spectrum will be generated using
        :func:`~pypeit.wavemodel.nearIR_modelsky` and the spectral resolution of
        obj_skyspec. If obj_skyspec is None, then sky_file cannot be 'model'.
    obj_skyspec : :class:`~pypeit.onespec.OneSpec`, optional
        Sky spectrum associated with the science target. This must be provided
        if sky_file is 'model'.
    spec_fwhm_pix : :obj:`float`, optional
        Spectral FWHM (in pixels) of the sky spectrum related to our object.

    Returns
    -------
    sky_spectrum : :class:`~pypeit.onespec.OneSpec`
        The sky spectrum
    arx_fwhm_pix : :obj:`float`
        The FWHM of the sky lines in pixels.
    """
    if sky_file != 'model':
        # Load Archive. Save the fwhm to avoid the performance hit from calling it on the archive sky spectrum
        # multiple times
        sky_spectrum = skyspec.load_sky_spectrum(sky_file)
        # get arxiv sky spectrum resolution (FWHM in pixels)
        arx_fwhm_pix = autoid.measure_fwhm(sky_spectrum.flux, sigdetect=4., fwhm=4.)
        if arx_fwhm_pix is None:
            raise PypeItError('Failed to measure the spectral FWHM of the archived sky spectrum. '
                       'Not enough sky lines detected.')
    elif obj_skyspec is not None:
        if spec_fwhm_pix is None:
            # measure spec_fwhm_pix
            spec_fwhm_pix = autoid.measure_fwhm(obj_skyspec.flux, sigdetect=4., fwhm=4.)
            if spec_fwhm_pix is None:
                log.warning('Failed to measure the spectral FWHM using the boxcar extracted sky spectrum. '
                          'Choose one of the provided sky files.')
        # get the spectral resolution of obj_skyspec
        # obj_skyspec spectral dispersion (Angstrom/pixel)
        obj_disp = np.median(np.diff(obj_skyspec.wave))
        # FWHM
        spec_fwhm = spec_fwhm_pix * obj_disp
        # Compute the resolution at the midpoints of the spectrum in the spectral direction
        midpix = obj_skyspec.wave.size // 2
        # R = lambda / dlambda
        res = obj_skyspec.wave[midpix] / spec_fwhm
        # get model sky spectrum
        wave_sky, flux_sky = wavemodel.nearIR_modelsky(res,
                                                       (obj_skyspec.wave.min() / 10000.,
                                                        obj_skyspec.wave.max() / 10000.),
                                                       dlam=obj_disp / 10000., flgd=False)
        sky_spectrum = onespec.OneSpec(wave_sky, None, flux_sky, fluxed=False)
        arx_fwhm_pix = spec_fwhm_pix
    else:
        raise PypeItError('Archived sky spectrum cannot be loaded. ')

    return sky_spectrum, arx_fwhm_pix


def get_sky_spectrum(sciimg, ivar, waveimg, thismask, global_sky, box_radius, trace_spat, pypeline, det):
    """ Obtain a boxcar extraction of the sky spectrum

    Args:
        sciimg  (`numpy.ndarray`_):
            Science image - shape (nspec, nspat)
        ivar  (`numpy.ndarray`_):
            Inverse variance of the science image - shape (nspec, nspat)
        waveimg (`numpy.ndarray`_):
            Wavelength image - shape (nspec, nspat)
        thismask (`numpy.ndarray`_):
            Good pixel mask (True=good) that indicates the pixels that should be included in the boxcar extraction
        global_sky (`numpy.ndarray`_):
            2D array of the global_sky fit - shape (nspec, nspat)
        box_radius (float):
            Radius of the boxcar extraction (in pixels)
        trace_spat (`numpy.ndarray`_):
            Spatial pixel values (usually the center of each slit) where the sky spectrum will be extracted.
            The shape of this array should be (nspec, nslits)
        pypeline (:obj:`str`):
            Name of the ``PypeIt`` pipeline method.  Allowed options are
            MultiSlit, Echelle, or IFU.
        det (:obj:`str`):
            The name of the detector or mosaic from which the spectrum will be
            extracted.  For example, DET01.

    Returns:
        :class:`~pypeit.onespec.OneSpec`: The boxcar-extracted sky spectrum.
    """
    wave, _, _, _, _, mask, _, _, counts_sky, _, _ = extract.extract_boxcar(
        box_radius, trace_spat, sciimg, ivar, thismask, waveimg, global_sky,
        trace_spec=np.arange(trace_spat.shape[0])
    )
    return onespec.OneSpec(wave[mask], None, counts_sky[mask], fluxed=False)


def calculate_image_phase(imref, imshift, gpm_ref=None, gpm_shift=None, maskval=None,
                          force_cc=False):
    """
    Perform a masked cross-correlation and optical flow calculation to robustly
    estimate the subpixel shifts of two images.

    If gpm_ref, gpm_shift, and maskval are all None, no pixels will be masked

    This routine (optionally) requires skimage to calculate the image phase. If
    skimage is not installed, a standard (unmasked) cross-correlation is used.


    Parameters
    ----------
    im_ref : `numpy.ndarray`_
        Reference image
    imshift : `numpy.ndarray`_
        Image that we want to measure the shift of (relative to im_ref)
    gpm_ref : `numpy.ndarray`_
        Mask of good pixels (True = good) in the reference image
    gpm_shift : `numpy.ndarray`_
        Mask of good pixels (True = good) in the shifted image
    maskval : float, optional
        If gpm_ref and gpm_shift are both None, a single value can be specified
        and this value will be masked in both images.
    force_cc : bool, optional
        If True, forces the use of the standard (unmasked) cross-correlation
        method, even if skimage is installed and the input images are the same
        shape.  This is useful for testing and debugging.

    Returns
    -------
    dec_diff : float
        Relative shift (in pixels) of image relative to im_ref (y direction).
        In order to align image with im_ref, dec_diff should be added to the
        y-coordinates of image
    ra_diff : float
        Relative shift (in pixels) of image relative to im_ref (x direction).
        In order to align image with im_ref, ra_diff should be added to the
        x-coordinates of image
    """
    if force_cc:
        return calculate_image_offset(imref, imshift)
    # Do some checks first
    try:
        from skimage.registration import optical_flow_tvl1, phase_cross_correlation
    except ImportError:
        log.warning("scikit-image is not installed. Adopting a basic image cross-correlation")
        return calculate_image_offset(imref, imshift)
    if imref.shape != imshift.shape:
        log.warning("Input images shapes are not equal. Adopting a basic image cross-correlation")
        return calculate_image_offset(imref, imshift)
    # Set the masks
    if gpm_ref is None:
        gpm_ref = np.ones(imref.shape, dtype=bool) if maskval is None else imref != maskval
    if gpm_shift is None:
        gpm_shift = np.ones(imshift.shape, dtype=bool) if maskval is None else imshift != maskval
    # Get a crude estimate of the shift
    shift, _, _ = phase_cross_correlation(imref, imshift, reference_mask=gpm_ref, moving_mask=gpm_shift)
    shift = shift.astype(int)
    # Extract the overlapping portion of the images
    exref = imref.copy()
    exshf = imshift.copy()
    if shift[0] != 0:
        if shift[0] < 0:
            exref = exref[:shift[0], :]
            exshf = exshf[-shift[0]:, :]
        else:
            exref = exref[shift[0]:, :]
            exshf = exshf[:-shift[0], :]
    if shift[1] != 0:
        if shift[1] < 0:
            exref = exref[:, :shift[1]]
            exshf = exshf[:, -shift[1]:]
        else:
            exref = exref[:, shift[1]:]
            exshf = exshf[:, :-shift[1]]
    # Compute the flow vector for a fine correction to the cross-correlation
    v, u = optical_flow_tvl1(exref, exshf)
    shift = shift.astype(float)
    shift[0] -= np.median(v)
    shift[1] -= np.median(u)
    # Return the total estimated shift
    return shift[0], shift[1]


def calculate_image_offset(im_ref, image, nfit=3):
    """Calculate the y,x offset between two images

    Args:
        im_ref (`numpy.ndarray`_):
            Reference image
        image (`numpy.ndarray`_):
            Image that we want to measure the shift of (relative to im_ref)
        nfit (int, optional):
            Number of pixels (left and right of the maximum) to include in
            fitting the peak of the cross correlation.

    Returns:
        tuple: Returns two floats, the y and x offset of the image.
          - dec_diff  -- Relative shift (in pixels) of image relative to im_ref (y direction).
            In order to align image with im_ref, dec_diff should be added to the
            y-coordinates of image
          - ra_diff --  Relative shift (in pixels) of image relative to im_ref (x direction).
            In order to align image with im_ref, ra_diff should be added to the
            x-coordinates of image
    """
    # Subtract median (should be close to zero, anyway)
    image -= np.median(image)
    im_ref -= np.median(im_ref)

    # cross correlate (note, convolving seems faster)
    ccorr = signal.correlate2d(im_ref, image, boundary='fill', mode='same')
    #ccorr = signal.fftconvolve(im_ref, image[::-1, ::-1], mode='same')

    # Find the maximum
    amax = np.unravel_index(np.argmax(ccorr), ccorr.shape)

    # Extract a small region around the maximum, and check the limits
    xlo, xhi = amax[0]-nfit, amax[0] + nfit+1
    ylo, yhi = amax[1]-nfit, amax[1] + nfit+1
    if xlo < 0: xlo = 0
    if xhi > ccorr.shape[0]-1: xhi = ccorr.shape[0]-1
    if ylo < 0: ylo = 0
    if yhi > ccorr.shape[1]-1: yhi = ccorr.shape[1]-1
    x = np.arange(xlo, xhi)
    y = np.arange(ylo, yhi)
    # Setup some initial parameters
    initial_guess = (np.max(ccorr), amax[0], amax[1], 3, 3, 0, 0)
    xx, yy = np.meshgrid(x, y, indexing='ij')

    # Fit the neighborhood of the maximum with a Gaussian to calculate the offset
    popt, _ = optimize.curve_fit(
        fitting.twoD_Gaussian, (xx, yy), ccorr[xlo:xhi, ylo:yhi].ravel(), p0=initial_guess
    )
    # Return the RA and DEC shift, in pixels
    xoff = 1 - (ccorr.shape[0] % 2)  # Need to add 1 for even shaped array
    yoff = 1 - (ccorr.shape[1] % 2)  # Need to add 1 for even shaped array
    return xoff + popt[1] - ccorr.shape[0]//2, yoff + popt[2] - ccorr.shape[1]//2
