"""
1D and quasi-2D weighted least-squares B-spline fitting.

This module provides three classes:

- :class:`Knots` — constructs and stores the fully padded knot vector using one
  of several placement strategies (fixed spacing, fixed count, index stride, or a
  pre-built vector).
- :class:`BSpline` — fits a 1D B-spline by weighted least squares.
- :class:`BSpline2D` — extends :class:`BSpline` with a polynomial dependence on a
  second variable, enabling quasi-2D fitting.

All classes are self-contained with no dependency on PypeIt infrastructure.  FITS
serialization for use within PypeIt is provided by
:class:`~pypeit.containers.bspline.BSplineContainer` and
:class:`~pypeit.containers.bspline.BSpline2DContainer` in
:mod:`pypeit.containers.bspline`.

Key design properties:

- All arrays use native C (row-major) memory order.
- The banded normal equations are assembled span-by-span and solved via
  :func:`_cholesky_banded` (LAPACK ``dpbtrf``) and
  :func:`scipy.linalg.cho_solve_banded` (LAPACK ``dpbtrs``).
- :func:`_cholesky_banded` returns the LAPACK ``info`` flag on failure instead of
  raising an exception, allowing degenerate breakpoints to be identified and masked
  without losing the failure location.
- The design matrix is cached between :meth:`BSpline.fit` calls, so repeated fits
  at the same ``x`` positions (e.g., within sigma-clipping loops) reuse it.
- The 2D coefficient array :attr:`BSpline2D.coeff` has shape ``(nc, npoly)``
  (knot index first), stored in C order.

References
----------
Algorithms adapted from IDL/PYDL bspline utilities:
  https://doi.org/10.5281/zenodo.1095150
"""

import warnings

from IPython import embed
import numpy as np
from scipy.linalg import cho_solve_banded, get_lapack_funcs

from pypeit.core import basis


def _cholesky_banded(ab, overwrite_ab=False, lower=False, check_finite=True):
    """
    Drop-in replacement for :func:`scipy.linalg.cholesky_banded` that returns
    the LAPACK ``info`` flag instead of raising
    :class:`~scipy.linalg.LinAlgError` when the matrix is not positive
    definite.

    ``info`` pinpoints the exact leading-minor order at which the
    factorization first failed, which is needed to identify the specific
    degenerate breakpoint; this is lost once
    :func:`scipy.linalg.cholesky_banded` converts it into a generic
    exception.

    Parameters
    ----------
    ab : :class:`numpy.ndarray`
        Banded matrix, in the format expected by
        :func:`scipy.linalg.cholesky_banded`.
    overwrite_ab : bool, optional
        Discard data in ``ab`` (may enhance performance).
    lower : bool, optional
        Whether ``ab`` is stored in lower- or upper-diagonal ordered form.
    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.

    Returns
    -------
    c : :class:`numpy.ndarray`
        Cholesky factorization of ``ab``, in the same banded format as
        ``ab``.  Only meaningful when ``info == 0``.
    info : int
        0 on success; otherwise the 1-indexed order of the leading minor at
        which the matrix first failed to be positive definite.
    """
    _ab = np.asarray_chkfinite(ab) if check_finite else np.asarray(ab)
    pbtrf, = get_lapack_funcs(('pbtrf',), (_ab,))
    c, info = pbtrf(_ab, lower=lower, overwrite_ab=overwrite_ab)
    if info < 0:
        raise ValueError(f'illegal value in {-info}-th argument of internal pbtrf')
    return c, info


def _contiguous_span_indices(lower, upper, npts):
    """
    Build per-point span indices if ``lower`` and ``upper`` partition
    ``[0, npts)`` contiguously in span order.

    Parameters
    ----------
    lower : :class:`numpy.ndarray` of int
        First data index (inclusive) in each span.
    upper : :class:`numpy.ndarray` of int
        Last data index (inclusive) in each span.
    npts : :obj:`int`
        Total number of data points.

    Returns
    -------
    :class:`numpy.ndarray` of int or None
        1D array of length ``npts`` giving the span index of each point, or
        ``None`` if the spans are empty, overlap, have gaps, or are not in
        ascending order.
    """
    nspan = len(lower)
    if nspan == 0 or npts == 0:
        return None
    counts = upper - lower + 1
    nonempty = counts > 0
    if not np.any(nonempty):
        return None
    lo_ne = lower[nonempty]
    hi_ne = upper[nonempty]
    if lo_ne[0] != 0 or hi_ne[-1] != npts - 1:
        return None
    if lo_ne.size > 1 and not np.all(lo_ne[1:] == hi_ne[:-1] + 1):
        return None
    return np.repeat(np.arange(nspan, dtype=np.intp), np.maximum(counts, 0))


def _bincount_outer_product(alpha, beta, design, y, w, span, nspan):
    """
    Accumulate the normal equations for a 2D outer-product design matrix.

    Each element of the per-span Gram blocks is a sum over the data in the
    span, which is calculated for all spans at once using
    :func:`numpy.bincount`.

    Parameters
    ----------
    alpha : :class:`numpy.ndarray`
        Banded Gram matrix, updated in place.
    beta : :class:`numpy.ndarray`
        Right-hand side vector, updated in place.
    design : :class:`_OuterProductDesign`
        Factored design matrix with the B-spline (``B``) and polynomial
        (``P``) basis functions.
    y : :class:`numpy.ndarray`
        Data values.
    w : :class:`numpy.ndarray` or None
        Data weights.
    span : :class:`numpy.ndarray` of int
        Span index of each data point.
    nspan : :obj:`int`
        Number of spans.
    """
    B = design.B
    P = design.P
    nord = B.shape[1]
    npoly = P.shape[1]
    Bw = B if w is None else B * w[:,np.newaxis]
    yw = y if w is None else y * w
    # Products of the polynomial basis functions.  The Gram matrix is symmetric in
    # (p, q), so only q >= p is needed.
    pp = {}
    for p in range(npoly):
        pp_p = P[:,p]
        for q in range(p, npoly):
            pp[(p, q)] = pp_p * P[:,q]
    # The coefficient of B-spline i and polynomial p is in row i * npoly + p of the
    # span block.  alpha stores the upper diagonals: the first index is col - row.
    for i in range(nord):
        bi = B[:,i]
        biw = Bw[:,i]
        yw_bi = yw * bi
        for p in range(npoly):
            row = i * npoly + p
            beta[row:row + nspan * npoly:npoly] += np.bincount(
                span, weights=yw_bi * P[:,p], minlength=nspan
            )
        # Products of B-spline i with itself
        bi_biw = biw * bi
        for p in range(npoly):
            row = i * npoly + p
            for q in range(p, npoly):
                col = i * npoly + q
                alpha[col - row, row:row + nspan * npoly:npoly] += (
                    np.bincount(
                        span, weights=bi_biw * pp[(p, q)],
                        minlength=nspan
                    )
                )
        # Products of B-splines i and j > i; each p != q term contributes to both
        # (i,p),(j,q) and (i,q),(j,p)
        for j in range(i + 1, nord):
            biw_bj = biw * B[:,j]
            for p in range(npoly):
                row_p = i * npoly + p
                col_p = j * npoly + p
                alpha[
                    col_p - row_p, row_p:row_p + nspan * npoly:npoly
                ] += np.bincount(
                    span, weights=biw_bj * pp[(p, p)], minlength=nspan
                )
                for q in range(p + 1, npoly):
                    bc = np.bincount(
                        span, weights=biw_bj * pp[(p, q)],
                        minlength=nspan
                    )
                    r1 = i * npoly + p
                    c1 = j * npoly + q
                    alpha[c1 - r1, r1:r1 + nspan * npoly:npoly] += bc
                    r2 = i * npoly + q
                    c2 = j * npoly + p
                    alpha[c2 - r2, r2:r2 + nspan * npoly:npoly] += bc


# ---------------------------------------------------------------------------
# Knots — knot-vector construction strategy
# ---------------------------------------------------------------------------

class Knots:
    """
    Construct and store breakpoints for B-spline fitting.

    The breakpoint knot vector is built lazily when :meth:`build` is called and
    then cached in :attr:`breakpoints`.

    When building the knots for any given fit, the parameters of this class are
    defined with respect to the independent coordinate (``x``) and the order
    (``nord``).  Note that ``x`` and ``nord`` do not need to be provided at
    instantiation; the breakpoints can be (re)constructed later using
    :meth:`build`.

    Parameters
    ----------
    interior : :class:`numpy.ndarray`, optional
        Interior knots supplied directly.  Any points outside the range of ``x``
        are omitted.
    spread : float, optional
        Scale factor used for spacing the phantom knots placed at the beginning
        and end of the fitting range.
    spacing : float, optional
        Fixed spacing in the ``x`` coordinate value between interior knots.
    count : int, optional
        Number of interior knots spanning the range of ``x``.
    stride : int or float, optional
        Place knots separated by this *number* of values in ``x``.
    full : :class:`numpy.ndarray`, optional
        Pre-built full padded knot vector.  Sorted and cast to float on input.
        If its length is less than twice the order of the fit (``nord``), it is
        padded by :meth:`_pad`.  When provided, all other strategy parameters
        are ignored.
    x : :class:`numpy.ndarray`, optional
        Independent variable used to determine interior breakpoints.  Ignored if
        :attr:`full` is not None, otherwise this must be provided and cannot be
        None.
    nord : int, optional
        B-spline order.  If provided, the breakpoints are built immediately
        using :meth:`build`.  If that method fails (e.g., because both ``x`` and
        ``full`` are not provided), the object is instantiated as if ``nord``
        was not provided.

    Notes
    -----
    The arguments ``spacing``, ``count``, and ``stride`` are mutually exclusive
    and given priority in that order.  That is, if ``spacing`` is provided, the
    other two are ignored, etc.

    The difference between ``spacing`` and ``stride`` is that ``spacing``
    requests a specific change in the ``x`` value, whereas ``stride`` simply
    requests a spacing between number of ``x`` values, regardless of whether or
    not ``x`` is a regular grid.
    """

    def __init__(
        self, interior=None, spread=1.0, spacing=None, count=None, stride=4, full=None, x=None,
        nord=None,
    ):
        self.interior = interior
        self.spread = spread
        self.spacing = spacing
        self.count = count
        self.stride = stride
        self.full = full
        self._breakpoints = None

        if nord is not None:
            try:
                self.build(x, nord)
            except ValueError as e:
                warnings.warn(
                    'Unable to build breakpoints at instantiation.  Error from build function: '
                    f'{e}'
                )

    @staticmethod
    def _pad(knots, nord, spread):
        """
        Pad a knot vector with ``nord - 1`` phantom knots at each end.

        The phantom spacing is ``(knots[1] - knots[0]) * spread``.

        Parameters
        ----------
        knots : :class:`numpy.ndarray`
            Interior knots (at least 2 elements).
        nord : int
            B-spline order.
        spread : float
            Scale factor for phantom-knot spacing.

        Returns
        -------
        :class:`numpy.ndarray`
            Full padded knot vector of length ``len(knots) + 2 * (nord - 1)``.
        """
        spacing = (knots[1] - knots[0]) * spread
        indx = np.arange(1, nord)
        return np.concatenate((
            knots[0] - spacing * indx[::-1], knots, knots[-1] + spacing * indx
        ))

    @property
    def breakpoints(self):
        """
        Full padded knot vector.

        Returns
        -------
        :class:`numpy.ndarray`
            The 1D array of breakpoints; if they are unavailable
            (i.e.,:meth:`build` has not yet been called successfully), None is
            returned.
        """
        return self._breakpoints

    def build(self, x, nord):
        """
        Construct and store the breakpoint vector.

        .. important::

            This *always* rebuilds the set of breakpoints.  If you want to
            access a pre-existing set of breakpoints, use :attr:`breakpoints`.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable used to determine interior breakpoints.
            Ignored if :attr:`full` is not None, otherwise this must be provided
            and cannot be None.
        nord : int
            B-spline order.

        Raises
        ------
        ValueError
            If :attr:`full` and ``x`` are both ``None``, the breakpoints cannot
            be defined.
        """
        if self.full is not None:
            _full = np.sort(self.full, kind='heapsort').astype(float)
            if _full.size < 2 * nord:
                _full = type(self)._pad(_full, nord, self.spread)
            self._breakpoints = _full
            return

        if x is None:
            raise ValueError(
                'A prebuilt full knot vector was not provided during instantiation.  The build '
                'function requires the x argument.'
            )

        sx = np.amin(x)
        ex = np.amax(x)
        if self.interior is None:
            if self.spacing is not None:
                if self.spacing >= ex - sx:
                    _interior = np.array([sx, ex])
                else:
                    _count = int((ex - sx) / self.spacing) + 1
                    _interior = np.linspace(sx, ex, _count)
            elif self.count is not None:
                _interior = np.linspace(sx, ex, max(self.count, 2))
            elif self.stride is not None:
                if self.stride < x.size:
                    _count = max(x.size / self.stride, 2.)
                    indx = (x.size / _count) * np.arange(_count)
                    _interior = np.interp(indx, np.arange(x.size, dtype=float), x)
                else:
                    _interior = np.array([sx, ex])
            else:
                raise ValueError('Insufficient information to set breakpoints.')
        else:
            _interior = np.sort(self.interior, kind='heapsort')
            w = (_interior >= sx) & (_interior <= ex)
            _interior = np.array([sx, ex]) if np.sum(w) < 2 else _interior[w]

        if _interior.size < 2:
            _interior = np.array([sx, ex])
        if _interior[0] > sx:
            _interior[0] = sx
        if _interior[-1] < ex:
            _interior[-1] = ex

        self._breakpoints = type(self)._pad(_interior, nord, self.spread).astype(float)

    def copy(self):
        """
        Return a copy of this instance.

        Strategy parameters are copied by value.  The built breakpoints
        array is deep-copied via :func:`numpy.copy`.

        Returns
        -------
        Knots
            A new instance with the same strategy parameters and a copy
            of the built breakpoints.
        """
        new = Knots.__new__(Knots)
        new.interior = self.interior
        new.spread = self.spread
        new.spacing = self.spacing
        new.count = self.count
        new.stride = self.stride
        new.full = self.full
        new._breakpoints = None if self._breakpoints is None else np.copy(self._breakpoints)
        return new


# ---------------------------------------------------------------------------
# BSpline — 1D weighted least-squares B-spline
# ---------------------------------------------------------------------------

class BSpline:
    r"""
    1D weighted least-squares B-spline fitting.

    Fits the model

    .. math::

        \hat{y}_i = \sum_k c_k B_k(x_i)

    in the weighted least-squares sense

    .. math::

        \min_c \sum_i w_i (y_i - \hat{y}_i)^2

    where :math:`w_i = \varepsilon^{-2}_i`, :math:`\varepsilon_i` are the
    1-sigma uncertainties, and :math:`B_k` are B-spline basis functions of order
    ``nord``.

    The normal equations :math:`(A^\top W A) c = A^\top W y` are assembled in
    banded storage and solved via banded Cholesky factorization
    (:func:`_cholesky_banded` and :func:`scipy.linalg.cho_solve_banded`).

    All arrays use native C (row-major) memory order.

    Parameters
    ----------
    x : :class:`numpy.ndarray`, optional
        Independent variable used to set breakpoints.  Passed to
        :meth:`Knots.build` when ``knots`` does not already hold a built
        knot vector.

    knots : :class:`Knots`, :class:`numpy.ndarray`, optional
        Fit breakpoints, which are defined by this parameter in one of the
        following ways:

            - If ``knots=None``, a default :class:`Knots` instance is created.
              Note that if ``x`` is provided, the code will attempt to construct
              the knots during instantiation.  See :class:`Knots` for the
              default construction parameters.

            - If a :class:`numpy.ndarray` is provided, this is treated as the
              pre-built, fully padded knot vector and used to instantiate
              :attr:`knots` as a :class:`Knots` instance (``knots`` is passed to
              :class:`Knots` using its ``full`` argument).

            - If the object is a :class:`Knots` instance, it is used as is.

    nord : int, optional
        B-spline order (default 4 = cubic).

    Attributes
    ----------
    nord : int
        B-spline order.
    knots : :class:`Knots`
        Breakpoint specification; holds the fully padded knot vector once
        built.
    bkpt_gpm : :class:`numpy.ndarray` of bool or None
        Boolean mask of shape ``(n_breakpoints,)`` indicating which
        breakpoints are active (``True``) or masked (``False``).
        ``None`` until the knots are first built.
    coeff : :class:`numpy.ndarray` or None
        Fitted B-spline coefficients of shape ``(nc,)`` where
        ``nc = breakpoints.size - nord``.  ``None`` until :meth:`fit` is
        called.
    icoeff : :class:`numpy.ndarray` or None
        Fitted inverse-covariance diagonal of the coefficient vector,
        shape ``(nc,)``.  ``None`` until :meth:`fit` is called.
    x : :class:`numpy.ndarray` or None
        Reference to the ``x`` array from the most recent :meth:`fit`
        call.  Not a copy.  ``None`` until :meth:`fit` is called.
    yfit : :class:`numpy.ndarray` or None
        Best-fit model evaluated at :attr:`x` from the most recent
        :meth:`fit` call.  ``None`` until :meth:`fit` is called.
    breakpoints : :class:`numpy.ndarray` or None
        Full padded knot vector (read-only property).  Delegates to
        :attr:`knots.breakpoints <Knots.breakpoints>`.
    """

    def __init__(self, x=None, knots=None, nord=4):
        self.nord = nord

        if isinstance(knots, np.ndarray):
            self.knots = Knots(full=knots)
        elif knots is None:
            self.knots = Knots() if x is None else Knots(x=x, nord=nord)
        else:
            self.knots = knots
            
        if not isinstance(self.knots, Knots):
            raise TypeError(
                'The knots provided to BSpline must be None, a numpy.ndarray, or a Knots '
                f'instance, not a {type(knots).__name__}.'
            )

        # Objects used during fitting, which hold the results and cache useful
        # data that can be used across multiple fits
        self.bkpt_gpm = None
        self.coeff = None
        self.icoeff = None
        self.x = None
        self.yfit = None
        self._cached_design = None

        if self.knots.breakpoints is None:
            # NOTE: This will fail quietly if there is a problem constructing
            # the breakpoints.
            self.reset_knots(x)

    @staticmethod
    def _find_spans(x, breakpoints, nord):
        """
        Find the B-spline interval index for each value in ``x``.

        For each ``x[i]``, returns the index ``j`` such that ``breakpoints[j] <=
        x[i] < breakpoints[j + 1]``, clipped to ``[nord - 1, n - 1]`` where ``n
        = breakpoints.size - nord``.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Data values.  **Must be monotonically non-decreasing.**
        breakpoints : :class:`numpy.ndarray`
            Active (unmasked) knot vector.
        nord : int
            B-spline order.

        Returns
        -------
        :class:`numpy.ndarray` of int, shape (N,)
            Span index for each element of ``x``.
        """
        n = breakpoints.size - nord
        return np.clip(np.searchsorted(breakpoints, x, side='right') - 1, nord - 1, n - 1)

    @staticmethod
    def _uniq(x):
        """
        Return the index of the last occurrence of each unique value
        in a sorted array.

        Used internally to identify the span boundaries of the design matrix.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            A sorted array (ascending).  Must be non-empty.

        Returns
        -------
        :class:`numpy.ndarray`
            Indices of the last occurrence of each unique value.

        Raises
        ------
        ValueError
            If ``x`` is empty.
        """
        if len(x) == 0:
            raise ValueError('No unique elements in an empty array.')
        return np.flatnonzero(
            np.concatenate(([True], x[1:] != x[:-1], [True]))
        )[1:] - 1

    def _poly_scale(self, n):
        """
        Convert a knot-span count to a total unknown count.

        For the 1D case this is the identity.  :class:`BSpline2D`
        overrides this to return ``n * self.npoly``.

        Parameters
        ----------
        n : int
            Number of active knot spans (or a span index).

        Returns
        -------
        int
            ``n`` (base class).
        """
        return n

    def _dedup_bad_cols(self, bad_cols):
        """
        Map bad Cholesky column indices to unique knot-span indices.

        For the 1D case (``npoly = 1``) column indices and span indices
        are identical.  :class:`BSpline2D` overrides this to fold
        multiple columns that belong to the same span via integer
        division by ``self.npoly``.

        Parameters
        ----------
        bad_cols : :class:`numpy.ndarray`
            Bad column indices returned by :meth:`_solve_banded`.

        Returns
        -------
        :class:`numpy.ndarray`
            Unique span indices corresponding to the bad columns.
        """
        return bad_cols[self._uniq(bad_cols)]

    def _bspline_basis(self, x, ileft):
        r"""
        Evaluate B-spline basis functions via the de Boor triangular recursion.

        For each data point ``x[i]``, evaluates the ``nord`` non-zero B-spline
        basis functions active at that point.  The recurrence relation is:

        .. math::

            B_{i,1}(x) &= 1 \\
            B_{i,k}(x) &= \frac{x - t_i}{t_{i+k-1} - t_i} B_{i,k-1}(x)
                        + \frac{t_{i+k} - x}{t_{i+k} - t_{i+1}} B_{i+1,k-1}(x)

        Parameters
        ----------
        x : :class:`numpy.ndarray`, shape (N,)
            Data values (sorted).
        ileft : :class:`numpy.ndarray` of int, shape (N,)
            Span index for each ``x[i]``, as returned by :meth:`_find_spans`.

        Returns
        -------
        :class:`numpy.ndarray`, shape (N, nord)
            B-spline basis values in C order.  ``vnikx[i, k]`` is the ``k``-th
            active basis function evaluated at ``x[i]``.
        """
        t = self.breakpoints[self.bkpt_gpm]
        vnikx = np.zeros((x.size, self.nord), dtype=x.dtype)
        deltap = np.zeros((x.size, self.nord), dtype=x.dtype)
        deltam = np.zeros((x.size, self.nord), dtype=x.dtype)
        j = 0
        vnikx[:, 0] = 1.0
        while j < self.nord - 1:
            deltap[:, j] = t[ileft + j + 1] - x
            deltam[:, j] = x - t[ileft - j]
            vmprev = 0.0
            for l in range(j + 1):
                vm = vnikx[:, l] / (deltap[:, l] + deltam[:, j - l])
                vnikx[:, l] = vm * deltap[:, l] + vmprev
                vmprev = vm * deltam[:, j - l]
            j += 1
            vnikx[:, j] = vmprev
        return vnikx

    def _build_design_matrix(self, x):
        """
        Construct the 1D B-spline design matrix.

        Returns the banded design matrix ``A`` of shape ``(N, nord)`` together with
        span boundary arrays ``lower`` and ``upper`` such that data points in the
        closed interval ``[lower[k], upper[k]]`` fall within B-spline span ``k``.

        Parameters
        ----------
        x : :class:`numpy.ndarray`, shape (N,)
            Independent variable values.  **Must be sorted in ascending order.**

        Returns
        -------
        A : :class:`numpy.ndarray`, shape (N, nord)
            Design matrix.  ``A[i, :]`` are the ``nord`` non-zero B-spline basis values
            at ``x[i]``.
        lower : :class:`numpy.ndarray` of int, shape (n - nord + 1,)
            First data index (inclusive) falling in each B-spline span.
        upper : :class:`numpy.ndarray` of int, shape (n - nord + 1,)
            Last data index (inclusive) falling in each B-spline span.
            ``upper[k] < lower[k]`` signals an empty span.

        Warns
        -----
        UserWarning
            If the number of active breakpoints is less than ``2 * nord``.
        """
        nbkpt = self.bkpt_gpm.sum()
        if nbkpt < 2 * self.nord:
            warnings.warn(f'Order ({self.nord}) too low for {nbkpt} breakpoints.')
            return None, None, None

        nx = x.size
        n = nbkpt - self.nord
        lower = np.zeros(n - self.nord + 1, dtype=int)
        upper = np.zeros(n - self.nord + 1, dtype=int) - 1

        # NOTE: _find_spans is used by both BSpline and BSpline2D, and there's
        # no need for the latter to override this base class method.  However,
        # just to somewhat future-proof the code, I specify type(self) here,
        # instead of using `BSpline._find_spans`.
        indx = type(self)._find_spans(x, self.breakpoints[self.bkpt_gpm], self.nord)
        A = self._bspline_basis(x, indx)

        aa = self._uniq(indx)
        upper[indx[aa] - self.nord + 1] = aa
        rindx = indx[::-1]
        bb = self._uniq(rindx)
        lower[rindx[bb] - self.nord + 1] = nx - bb - 1

        return A, lower, upper

    def _assemble_normal_equations(self, A, y, lower, upper, w=None):
        r"""
        Assemble the banded normal equations :math:`A^\top W A\,c = A^\top W y`.

        Constructs the symmetric positive-definite banded matrix ``alpha`` and
        right-hand-side vector ``beta`` for the weighted least-squares problem.
        ``alpha`` uses lower banded storage compatible with
        :func:`scipy.linalg.cholesky_banded` (``lower=True``):

        - ``alpha[0, j]`` = diagonal element :math:`(A^\top W A)_{j,j}`

        - ``alpha[k, j]`` = ``k``-th superdiagonal element :math:`(A^\top W A)_{j,j+k}`

        The matrix is assembled span-by-span.  For each span ``k``, the
        contribution is the ``(bw, bw)`` block :math:`A_k^\top W_k A_k` (and
        similarly for ``beta``), which is accumulated into the banded storage
        via the upper-triangle indices returned by :func:`numpy.triu_indices`.

        Parameters
        ----------
        A : :class:`numpy.ndarray`, shape (N, bw)
            Design matrix with bandwidth ``bw = nord * npoly``.
        y : :class:`numpy.ndarray`, shape (N,)
            Dependent variable.
        lower : :class:`numpy.ndarray` of int
            First data index (inclusive) in each B-spline span.
        upper : :class:`numpy.ndarray` of int
            Last data index (inclusive) in each B-spline span.
        w : :class:`numpy.ndarray`, shape (N,), optional
            Inverse-variance weights.  When ``None`` (default), unit weights
            are assumed and no weight array is allocated.

        Returns
        -------
        alpha : :class:`numpy.ndarray`, shape (bw, nfull + bw)
            Banded normal-equations matrix.  The extra ``bw`` trailing columns
            absorb out-of-bounds scatter during the span-by-span assembly loop;
            only the first ``nfull`` columns are passed to the Cholesky solver.
        beta : :class:`numpy.ndarray`, shape (nfull + bw,)
            Right-hand side vector (padded by ``bw`` zeros).
        """
        goodbk = self.bkpt_gpm[self.nord:]
        nn = int(goodbk.sum())
        bw = A.shape[1]
        nfull = self._poly_scale(nn)
        nspan = nn - self.nord + 1
        npts = A.shape[0]
        stride = self._poly_scale(1)

        alpha = np.zeros((bw, nfull + bw), dtype=float)
        beta = np.zeros(nfull + bw, dtype=float)
        if nspan <= 0:
            return alpha, beta

        lazy = isinstance(A, _OuterProductDesign)

        # Use np.bincount when there are many spans with few points, where the
        # overhead of looping over the spans dominates.  Here, n_bc is the number
        # of bincount calls.  The limits are empirical and only affect the
        # execution time; both approaches agree to within round-off.
        if npts <= 1_000_000:
            if lazy:
                nord = self.nord
                npoly = A.P.shape[1]
                n_bc = (
                    (nord * (nord + 1) // 2) * (npoly * (npoly + 1) // 2) + nord * npoly
                )
            else:
                n_bc = bw * (bw + 1) // 2 + bw
            if npts * n_bc < 2000 * nspan:
                span = _contiguous_span_indices(lower[:nspan], upper[:nspan], npts)
                if span is not None:
                    if lazy:
                        _bincount_outer_product(alpha, beta, A, y, w, span, nspan)
                        return alpha, beta

                    aw = A if w is None else A * w[:,np.newaxis]
                    yw = y if w is None else y * w
                    for r in range(bw):
                        beta[r:r + nspan * stride:stride] += np.bincount(
                            span, weights=yw * A[:,r], minlength=nspan
                        )
                        ar_w = aw[:,r]
                        for c in range(r, bw):
                            alpha[c - r, r:r + nspan * stride:stride] += np.bincount(
                                span, weights=ar_w * A[:,c], minlength=nspan
                            )
                    return alpha, beta

        sqrt_w = None if w is None else np.sqrt(w)
        yw = y if w is None else y * sqrt_w

        # Upper-triangle indices of a (bw, bw) Gram block.
        # Scatter rule: superdiagonal = bi_col - bi_row; alpha column = bi_row + itop.
        bi_row, bi_col = np.triu_indices(bw)
        d_idx = bi_col - bi_row

        if lazy:
            B_w = A.B if sqrt_w is None else A.B * sqrt_w[:,np.newaxis]
            P = A.P
            for k in range(nspan):
                if upper[k] < lower[k]:
                    continue
                sl = slice(lower[k], upper[k] + 1)
                itop = k * stride
                a2 = (B_w[sl,:,np.newaxis] * P[sl,np.newaxis,:]).reshape(-1, bw)
                work = a2.T @ a2
                alpha[d_idx, bi_row + itop] += work[bi_row, bi_col]
                beta[itop:min(itop, nfull) + bw] += yw[sl] @ a2
            return alpha, beta

        for k in range(nspan):
            if upper[k] < lower[k]:
                continue
            sl = slice(lower[k], upper[k] + 1)
            itop = k * stride
            # Whiten the design matrix one span at a time, rather than making
            # a whitened copy of the whole (N, bw) matrix up front.
            a2 = A[sl, :] if sqrt_w is None else A[sl, :] * sqrt_w[sl, np.newaxis]
            work = a2.T @ a2                        # (bw, bw) Gram block
            alpha[d_idx, bi_row + itop] += work[bi_row, bi_col]
            beta[itop:min(itop, nfull) + bw] += yw[sl] @ a2

        return alpha, beta

    def _solve_banded(self, alpha, beta, mininf):
        r"""
        Solve the banded normal equations via LAPACK banded Cholesky.

        Uses :func:`_cholesky_banded` (LAPACK ``dpbtrf``) and
        :func:`scipy.linalg.cho_solve_banded` (LAPACK ``dpbtrs``).

        Before calling LAPACK, each diagonal entry of ``alpha`` is checked
        against ``mininf`` and for finiteness.  If any fail, the corresponding
        column indices are returned immediately without attempting a
        decomposition.

        Parameters
        ----------
        alpha : :class:`numpy.ndarray`, shape (bw, nfull + bw)
            Banded normal-equations matrix from
            :meth:`_assemble_normal_equations`.
        beta : :class:`numpy.ndarray`, shape (nfull + bw,)
            Right-hand side vector.
        mininf : float
            Threshold below which a diagonal entry is treated as degenerate.

        Returns
        -------
        sol : :class:`numpy.ndarray` or None
            Solution vector of length ``nfull``, or ``None`` on failure.
        chol : :class:`numpy.ndarray` or None
            Cholesky factor (same banded format as ``alpha[:, :nfull]``), or
            ``None`` on failure.  ``chol[0, :]`` is the diagonal of the factor
            (stored as :attr:`icoeff` via :meth:`_update_coefficients`).
        bad_cols : :class:`numpy.ndarray`
            ``np.array([-1])`` signals success; otherwise the indices of
            degenerate diagonal entries.
        """
        bw = alpha.shape[0]
        nfull = alpha.shape[1] - bw

        # Pre-check for degenerate diagonal entries
        neg_mask = (alpha[0, :nfull] <= mininf) | ~np.isfinite(alpha[0, :nfull])
        if neg_mask.any():
            return None, None, neg_mask.nonzero()[0]

        chol, info = _cholesky_banded(alpha[:, :nfull], lower=True)
        if info > 0:
            # `info` is the 1-indexed order of the leading minor where the
            # factorization first failed; report that column directly rather
            # than guessing from the (possibly all-positive) diagonal.
            return None, None, np.array([info - 1])

        sol = cho_solve_banded((chol, True), beta[:nfull])
        return sol, chol, np.array([-1])

    def _update_coefficients(self, sol, chol, goodbk_idx):
        """
        Store solution coefficients and Cholesky diagonal in instance attributes.

        Parameters
        ----------
        sol : :class:`numpy.ndarray`, shape (nfull,) = (nn,) for 1D
            Solution vector from :meth:`_solve_banded`.
        chol : :class:`numpy.ndarray`, shape (bw, nfull)
            Cholesky factor; ``chol[0, :]`` is the diagonal (stored in
            :attr:`icoeff`).
        goodbk_idx : :class:`numpy.ndarray` of int
            Indices within :attr:`coeff` of the currently active breakpoints.
        """
        nn = len(goodbk_idx)
        self.coeff[goodbk_idx] = sol[:nn].astype(self.coeff.dtype)
        self.icoeff[goodbk_idx] = chol[0, :nn].astype(self.icoeff.dtype)

    def _evaluate_model(self, A, lower, upper):
        r"""
        Evaluate the fitted B-spline model at the points encoded in ``A``.

        For each active span ``k``, computes:

        .. math::

            \hat{y}[\mathtt{lower}[k]:\mathtt{upper}[k]+1]
            = A[\mathtt{lower}[k]:\mathtt{upper}[k]+1, :]\; c_k

        where :math:`c_k = \mathtt{coeff}[k:k+\mathtt{nord}]` is the local
        coefficient block for span ``k``.

        Parameters
        ----------
        A : :class:`numpy.ndarray`, shape (N, nord)
            Design matrix from :meth:`_build_design_matrix`.
        lower : :class:`numpy.ndarray` of int
            First data index (inclusive) in each span.
        upper : :class:`numpy.ndarray` of int
            Last data index (inclusive) in each span.

        Returns
        -------
        :class:`numpy.ndarray`, shape (N,)
            Fitted model values.
        """
        n = int(self.bkpt_gpm.sum()) - self.nord
        coeffbk = self.bkpt_gpm[self.nord:].nonzero()[0]
        goodcoeff = self.coeff[coeffbk]  # (nn,)

        nspan = n - self.nord + 1
        npts = A.shape[0]
        yfit = np.zeros(npts, dtype=float)
        if nspan <= 0:
            return yfit

        # Evaluate all spans at once if there are few points per span.  The limit is
        # empirical and only affects the execution time.
        if npts < 128 * nspan:
            span = _contiguous_span_indices(lower[:nspan], upper[:nspan], npts)
            if span is not None:
                chunk = 65536
                offs = np.arange(self.nord)
                for start in range(0, npts, chunk):
                    sl = slice(start, start + chunk)
                    yfit[sl] = np.einsum(
                        'ni,ni->n', A[sl], goodcoeff[span[sl,np.newaxis] + offs]
                    )
                return yfit

        for k in range(nspan):
            if lower[k] <= upper[k]:
                sl = slice(lower[k], upper[k] + 1)
                yfit[sl] = A[sl, :] @ goodcoeff[k:k + self.nord]
        return yfit

    def _mask_breakpoints(self, bad_cols):
        """
        Mask breakpoints corresponding to degenerate Cholesky columns.

        Maps the bad column indices returned by :meth:`_solve_banded` back to
        breakpoint indices and masks a neighbourhood of size ``nord`` centred on
        each problem location.  After masking, the design matrix cache is
        invalidated so that the next :meth:`fit` call rebuilds it.

        Parameters
        ----------
        bad_cols : :class:`numpy.ndarray`
            Column indices flagged by :meth:`_solve_banded`.

        Returns
        -------
        int
            Value is -1 if masking succeeded (caller should retry :meth:`fit`),
            or -2 if too few breakpoints remain (caller should abort).
        """
        if not isinstance(bad_cols, np.ndarray):
            bad_cols = np.array([bad_cols])
        goodbkpt = np.where(self.bkpt_gpm)[0]
        nbkpt = len(goodbkpt)
        if nbkpt <= 2 * self.nord:
            warnings.warn('Fewer good break points than order of b-spline. Returning...')
            return -2

        hmm = self._dedup_bad_cols(bad_cols)

        n = nbkpt - self.nord
        if np.any(hmm >= n):
            warnings.warn('Not enough unique points in Cholesky decomposition. Returning...')
            return -2
        test = np.zeros(nbkpt, dtype=bool)
        for jj in range(-int(np.ceil(self.nord / 2)), int(self.nord / 2.)):
            foo = np.where((hmm + jj) > 0, hmm + jj, np.zeros(hmm.shape, dtype=hmm.dtype))
            inside = np.where(
                foo + self.nord < n - 1, foo + self.nord,
                np.zeros(hmm.shape, dtype=hmm.dtype) + n - 1,
            )
            if len(inside) > 0:
                test[inside] = True

        if not test.any():
            return -2

        reality = goodbkpt[test]
        if not self.bkpt_gpm[reality].any():
            return -2

        self.bkpt_gpm[reality] = False
        self._cached_design = None  # Mask changed — invalidate design cache
        return -1

    def _fit_gpm(self, x):
        """
        Compute the good-pixel mask for evaluation points ``x``.

        Returns ``True`` for points within the valid fitting range and
        ``False`` for points outside the outermost active breakpoints or
        within gaps created by masked breakpoints.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable at the evaluation points.

        Returns
        -------
        :class:`numpy.ndarray` of bool
            Boolean mask with the same shape as ``x``.
        """
        n = self.bkpt_gpm.sum() - self.nord
        goodbk = self.bkpt_gpm.nonzero()[0]
        gb = self.breakpoints[goodbk]

        gpm = np.ones(x.shape, dtype=bool)
        gpm[(x < gb[self.nord - 1]) | (x > gb[n])] = False
        hmm = (np.diff(goodbk) > 2).nonzero()[0]
        if hmm.size > 0:
            for jj in range(hmm.size):
                gpm[
                    (x >= self.breakpoints[goodbk[hmm[jj]]])
                    & (x <= self.breakpoints[goodbk[hmm[jj] + 1] - 1])
                ] = False

        return gpm

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    @property
    def breakpoints(self):
        """
        Full padded knot vector.

        Returns
        -------
        :class:`numpy.ndarray`
            Delegates to :attr:`knots.breakpoints <Knots.breakpoints>`.
        """
        return self.knots.breakpoints

    def fit(self, x, y, ivar=None, reset_knots=False):
        """
        Fit a weighted least-squares B-spline to ``(x, y)``.

        The design matrix is cached: if ``x`` has the same shape as the
        previous call *and* the breakpoint mask has not changed, the cached
        matrix is reused.  This makes repeated calls (e.g. sigma-clipping loops)
        efficient.

        .. note::

            ``x`` must be **sorted in ascending order** before being passed
            to this method.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable (sorted ascending).
        y : :class:`numpy.ndarray`
            Dependent variable.
        ivar : :class:`numpy.ndarray`, optional
            Inverse variance of ``y``.  Zero entries are effectively masked.
            If not provided, uniform unit weights are used.
        reset_knots : bool, optional
            Regardless of any existing breakpoints, reset the breakpoints using
            :attr:`knots` and ``x``.

        Returns
        -------
        err : int
            Set to 0 on success; -1 if breakpoints were masked (Cholesky was
            degenerate — caller should retry); and -2 on failure (too few active
            breakpoints).
        yfit : :class:`numpy.ndarray`
            Fitted B-spline evaluated at ``x``.
        """
        # Breakpoints must be established before reset_coeff (which reads
        # breakpoints.size to allocate the coefficient arrays).
        if reset_knots or self.breakpoints is None:
            self.reset_knots(x, required=True)

        # Build or retrieve the cached design matrix.  Must follow reset_knots
        # so the cache-empty state is visible when determining whether to rebuild.
        if self._cached_design is None or x is not self.x:
            self._cached_design = self._build_design_matrix(x)
            self.x = x
        A, lower, upper = self._cached_design
        if A is None:
            self.yfit = np.zeros(y.shape, dtype=float)
            return -2, self.yfit

        # Count active breakpoints and exit early if too few to support a fit.
        goodbk = self.bkpt_gpm[self.nord:]
        nn = goodbk.sum()
        if nn < self.nord:
            self.yfit = np.zeros(y.shape, dtype=float)
            return -2, self.yfit

        # Allocate coefficient arrays when needed.  Must follow reset_knots,
        # which nulls coeff on a knot reset.
        if self.coeff is None or self.icoeff is None:
            self.reset_coeff()

        # Assemble and solve the banded normal equations.
        alpha, beta = self._assemble_normal_equations(A, y, lower, upper, w=ivar)
        nfull = self._poly_scale(nn)
        mininf = 1.0e-10 * (y.size if ivar is None else ivar.sum()) / nfull
        sol, chol, bad_cols = self._solve_banded(alpha, beta, mininf)

        self.yfit = self._evaluate_model(A, lower, upper)
        if bad_cols[0] != -1:
            return self._mask_breakpoints(bad_cols), self.yfit

        goodbk_idx = goodbk.nonzero()[0]
        self._update_coefficients(sol, chol, goodbk_idx)
        self.yfit = self._evaluate_model(A, lower, upper)
        return 0, self.yfit

    def value(self, x, interpolate=False):
        """
        Evaluate the fitted B-spline at arbitrary ``x`` positions.

        Sorts ``x`` internally so that :meth:`_find_spans` receives a monotone
        input, then un-sorts the result before returning.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable at which to evaluate the fit.
        interpolate : bool, optional
            When ``True`` and ``x is not self.x``, linearly interpolate
            :attr:`yfit` at ``x`` using :func:`numpy.interp` instead of
            rebuilding the design matrix.  Faster for dense new grids but
            less accurate than full B-spline evaluation.  Default ``False``.

        Returns
        -------
        yfit : :class:`numpy.ndarray`
            Fitted model values at ``x``.
        mask : :class:`numpy.ndarray` of bool
            ``True`` where the evaluation is within the valid fitting range
            (between the outermost good breakpoints, excluding any gaps created
            by masked breakpoints).
        """
        gpm = self._fit_gpm(x)

        if x is self.x:
            return self.yfit, gpm

        if interpolate:
            return np.interp(x, self.x, self.yfit), gpm

        xsort = x.argsort(kind='stable')
        A, lower, upper = self._build_design_matrix(x[xsort])
        yfit = self._evaluate_model(A, lower, upper)
        return yfit[np.argsort(xsort, kind='stable')], gpm

    def reset_knots(self, x, required=False):
        """
        Reset the breakpoints provided a set of independent coordinates.

        This is essentially a wrapper for :meth:`Knots.build` with some
        additional setup of the attributes of this class.

        .. warning::

            Regardless of the outcome of this function, the coefficent arrays
            (:attr:`coeff` and :attr:`icoeff`) are reset to None.  Use
            :meth:`reset_coeff` to reset them.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable used to set breakpoints, which is passed
            directly to :meth:`Knots.build`.
        required : bool, optional
            If True, this function must yield a viable set of breakpoints for
            the code to continue; if :meth:`Knots.build` fails, this function
            re-raises the exception.  If False, any failures are caught and
            quietly handled.
        """
        # Reset all of the coefficient and all caching attributes when the
        # breakpoints are reset.
        self.coeff = None
        self.icoeff = None
        self._cached_design = None

        try:
            self.knots.build(x, self.nord)
        except ValueError:
            self.bkpt_gpm = None
            if required:
                raise   # Re-raise the exception
        else:
            self.bkpt_gpm = np.ones(self.breakpoints.size, dtype=bool)

    def reset_coeff(self):
        """
        Reset coefficient arrays to zero.

        Does *not* reset the breakpoints or mask.  Does *not* invalidate the
        design matrix cache (breakpoints have not changed).
        """
        if self.breakpoints is None:
            raise ValueError(
                'Cannot instantiate the coefficient arrays before the breakpoints have been '
                'established.  First run reset_knots().'
            )
        nc = self.breakpoints.size - self.nord
        self.coeff = np.zeros(nc, dtype=float)
        self.icoeff = np.zeros(nc, dtype=float)

    def copy(self):
        """
        Return a deep copy of this instance.

        The design matrix cache is *not* copied (the copy starts with a
        cold cache).

        Returns
        -------
        BSpline
            A new instance with copies of all stored arrays.
        """
        new = BSpline.__new__(BSpline)
        new.nord = self.nord
        new.knots = self.knots.copy()
        new.bkpt_gpm = np.copy(self.bkpt_gpm)
        new.coeff = np.copy(self.coeff)
        new.icoeff = np.copy(self.icoeff)
        new.x = self.x
        new.yfit = None if self.yfit is None else np.copy(self.yfit)
        new._cached_design = None
        return new


# ---------------------------------------------------------------------------
# BSpline2D — B-spline with polynomial second-variable dependence
# ---------------------------------------------------------------------------

class _OuterProductDesign:
    r"""
    The 2D B-spline design matrix, with rows computed on demand.

    Row :math:`i` of the 2D design matrix is the outer product of the
    B-spline basis :math:`B_i` (length ``nord``) and the polynomial basis
    :math:`P_i` (length ``npoly``).  Storing ``B`` and ``P`` instead of their
    ``(N, nord * npoly)`` product reduces the memory held by the
    :class:`BSpline2D` design-matrix cache (``P`` is already held as
    :attr:`BSpline2D.P`).  Indexing returns exactly the same values as
    slicing the dense matrix built by :meth:`BSpline2D._build_design_matrix`,
    so the fit is unchanged.

    Only the access patterns used by :meth:`BSpline._assemble_normal_equations`
    and :meth:`BSpline2D._evaluate_model` are supported: ``A.shape`` and
    ``A[rows, :]`` (or ``A[rows]``) for a row slice ``rows``.

    Parameters
    ----------
    B : :class:`numpy.ndarray`, shape (N, nord)
        B-spline basis values.
    P : :class:`numpy.ndarray`, shape (N, npoly)
        Polynomial basis values.
    """
    def __init__(self, B, P):
        self.B = B
        self.P = P
        self.shape = (B.shape[0], B.shape[1] * P.shape[1])

    def __getitem__(self, key):
        rows, cols = key if isinstance(key, tuple) else (key, slice(None))
        if cols != slice(None):
            raise IndexError('_OuterProductDesign only supports selecting rows.')
        # Same element-wise products as the broadcast in
        # BSpline2D._build_design_matrix, but einsum is ~2x faster for the
        # short (npoly) inner dimension.
        A_3d = np.einsum('ni,nj->nij', self.B[rows], self.P[rows])
        return A_3d.reshape(A_3d.shape[0], self.shape[1])


class BSpline2D(BSpline):
    r"""
    B-spline with polynomial dependence on a second variable.

    Extends :class:`BSpline` to handle quasi-2D fitting where the model is:

    .. math::

        \hat{y}_i = \sum_{j,k} c_{jk}\, B_j(x_i)\, P_k(\xi_i)

    where :math:`B_j` are B-spline basis functions, :math:`P_k` is the ``k``-th
    polynomial basis function (Legendre, Chebyshev, or power), and :math:`\xi_i
    = 2(x_{2,i} - x_{\min}) / (x_{\max} - x_{\min}) - 1` is the normalised
    second variable.

    ``basis_x`` is an optional keyword argument in :meth:`fit` and
    :meth:`value`; it is required when ``basis`` is a string and may be omitted
    when ``basis`` is a pre-built array.

    The 2D coefficient array :attr:`coeff` has shape ``(nc, npoly)`` (knot index
    first), stored in C order.

    .. warning::

        ``basis_x`` must be statistically independent of ``x``.  If ``basis_x``
        is a smooth, monotonic function of ``x``, the polynomial-B-spline
        product columns become nearly linearly dependent within each span,
        making the normal equations ill-conditioned.

    Parameters
    ----------
    x : :class:`numpy.ndarray`, optional
        Independent variable used to set breakpoints.
    knots : :class:`Knots` or :class:`numpy.ndarray` or None
        Breakpoint specification forwarded to :class:`BSpline.__init__`.
    nord : int, optional
        B-spline order (default 4 = cubic).

    Attributes
    ----------
    npoly : int or None
        Number of polynomial basis functions along the second variable.
        ``None`` until :meth:`fit` is called.
    xmin : float or None
        Lower bound used to normalise ``basis_x`` to ``[-1, +1]``.  ``None``
        when the fit was performed with a pre-built basis array.
    xmax : float or None
        Upper bound used to normalise ``basis_x`` to ``[-1, +1]``.  ``None``
        when the fit was performed with a pre-built basis array.
    funcname : str or None
        Name of the polynomial family (``'legendre'``, ``'chebyshev'``,
        ``'poly'``, or ``'poly1'``).  ``None`` when the fit was performed
        with a pre-built basis array.
    P : :class:`numpy.ndarray` or None
        Polynomial basis matrix of shape ``(N, npoly)`` corresponding to
        the current cached design matrix.  ``None`` until :meth:`fit` is
        called; updated by :meth:`fit` on each cache miss and temporarily
        by :meth:`value` (which restores the training ``P`` on return).
    basis_x : :class:`numpy.ndarray` or None
        Reference to the ``basis_x`` array from the most recent :meth:`fit`
        call that rebuilt the design matrix.  Not a copy.  ``None`` until
        :meth:`fit` first builds the design matrix.

    Notes
    -----
    The attributes listed above are **in addition** to those inherited from
    :class:`BSpline`.

    The polynomial-basis parameters ``npoly``, ``xmin``, ``xmax``, and
    ``funcname`` are set as instance attributes by :meth:`fit`, not by the
    constructor, and so are ``None`` until the first :meth:`fit` call.
    """
    def __init__(self, x=None, knots=None, nord=4):
        super().__init__(x=x, knots=knots, nord=nord)

        self.npoly = None
        self.xmin = None
        self.xmax = None
        self.funcname = None
        self.P = None
        self.basis_x = None

    def _poly_scale(self, n):
        """
        Convert a knot-span count to a total unknown count.

        Overrides the base-class identity with ``n * self.npoly``.

        Parameters
        ----------
        n : int
            Number of active knot spans (or a span index).

        Returns
        -------
        int
            ``n * self.npoly``.
        """
        return n * self.npoly

    def _dedup_bad_cols(self, bad_cols):
        """
        Map bad Cholesky column indices to unique knot-span indices.

        Overrides the base-class implementation to account for the
        ``npoly`` polynomial terms packed into each knot span.

        Parameters
        ----------
        bad_cols : :class:`numpy.ndarray`
            Bad column indices returned by :meth:`_solve_banded`.

        Returns
        -------
        :class:`numpy.ndarray`
            Unique span indices corresponding to the bad columns.
        """
        return bad_cols[self._uniq(bad_cols // self.npoly)] // self.npoly

    def _normalize_basis_x(self, basis_x, xmin=None, xmax=None):
        """
        Map ``basis_x`` linearly to the interval ``[-1, +1]``.

        Uses ``xmin`` and ``xmax`` as the normalisation range, falling back to
        :attr:`xmin` and :attr:`xmax` when the keyword arguments are ``None``.
        If either bound is still ``None`` after the fallback, the respective
        extreme of ``basis_x`` is used for that bound.  If the two bounds are
        equal, ``xmax`` is locally adjusted to ``xmin + 1`` with a warning.
        If the range of ``basis_x`` is not fully covered, a warning is issued.

        This method does not write to any instance attributes.  Callers that
        need to initialise :attr:`xmin` / :attr:`xmax` from data (e.g.
        :meth:`_resolve_basis`) must do so explicitly before calling.

        Parameters
        ----------
        basis_x : :class:`numpy.ndarray`
            Second variable values.
        xmin : float or None, optional
            Lower normalisation bound.  Falls back to :attr:`xmin` when
            ``None``.
        xmax : float or None, optional
            Upper normalisation bound.  Falls back to :attr:`xmax` when
            ``None``.

        Returns
        -------
        :class:`numpy.ndarray`
            Normalised second variable in ``[-1, +1]``.
        """
        if xmin is None:
            xmin = self.xmin
        if xmax is None:
            xmax = self.xmax
        if xmin is None:
            xmin = basis_x.min()
        if xmax is None:
            xmax = basis_x.max()
        if xmin == xmax:
            xmax = xmin + 1
            warnings.warn(
                'Minimum and maximum value used to rescale the range for x2 are identical.  '
                'Adjusting xmax but be wary of the output!'
            )
        if xmin > basis_x.min() or xmax < basis_x.max():
            warnings.warn(
                'Rescaled range for basis_x will not remap linearly to the range [-1,1]!'
            )
        return 2.0 * (basis_x - xmin) / (xmax - xmin) - 1.0

    def _poly_basis(self, basis_x_norm, funcname=None, npoly=None):
        """
        Evaluate the polynomial basis in the normalised second variable.

        Dispatches on ``funcname`` to build the ``(N, npoly)`` polynomial
        basis matrix.

        Parameters
        ----------
        basis_x_norm : :class:`numpy.ndarray`, shape (N,)
            Second variable values normalised to ``[-1, +1]``.
        funcname : str or None, optional
            Polynomial family name.  Falls back to :attr:`funcname` when
            ``None``.
        npoly : int or None, optional
            Number of polynomial terms.  Falls back to :attr:`npoly` when
            ``None``.

        Returns
        -------
        :class:`numpy.ndarray`, shape (N, npoly)
            Polynomial basis values.  ``P[i, k]`` is the ``k``-th basis function
            evaluated at ``basis_x_norm[i]``.

        Raises
        ------
        ValueError
            If the resolved ``funcname`` is not one of the recognised types.
        """
        _funcname = self.funcname if funcname is None else funcname
        _npoly = self.npoly if npoly is None else npoly
        match _funcname:
            case 'poly':
                P = basis.fpoly(basis_x_norm, _npoly)
            case 'poly1':
                P = basis.fpoly(basis_x_norm, _npoly + 1)[:, 1:]
            case 'chebyshev':
                P = basis.fchebyshev(basis_x_norm, _npoly)
            case 'legendre':
                P = basis.flegendre(basis_x_norm, _npoly)
            case _:
                raise ValueError(
                    f"Unknown funcname '{_funcname}'.  "
                    "Use 'legendre', 'chebyshev', 'poly', or 'poly1'."
                )
        return P

    def _build_design_matrix(self, x, P=None, npoly=None, lazy=False):
        r"""
        Construct the 2D B-spline design matrix via a vectorised outer product.

        The design matrix has shape ``(N, bw)`` where ``bw = nord * npoly`` and:

        .. math::

            A_{i,\, ii \cdot \mathtt{npoly} + jj}
            = B_{i, ii} \cdot P_{i, jj}

        This is computed without any nested loops by broadcasting:

        .. code-block:: python

            A_3d = B[:, :, np.newaxis] * P[:, np.newaxis, :]  # (N, nord, npoly)
            A = A_3d.reshape(N, nord * npoly)                   # view, no copy

        Parameters
        ----------
        x : :class:`numpy.ndarray`, shape (N,)
            Independent variable (sorted ascending).
        P : :class:`numpy.ndarray` or None, optional
            Polynomial basis matrix of shape ``(N, npoly)``.  Falls back to
            :attr:`P` when ``None``.
        npoly : int or None, optional
            Number of polynomial terms, used for the final reshape.  Falls
            back to :attr:`npoly` when ``None``.
        lazy : bool, optional
            Instead of the dense matrix, return an
            :class:`_OuterProductDesign`, which holds only ``B`` and ``P`` and
            computes rows of ``A`` when they are indexed.  Used by
            :meth:`fit` to keep the cached design matrix small, and by
            :meth:`value`, which never needs the dense matrix.

        Returns
        -------
        A : :class:`numpy.ndarray` or :class:`_OuterProductDesign`, shape (N, bw)
            Design matrix.
        lower : :class:`numpy.ndarray` of int
            First data index (inclusive) in each B-spline span.
        upper : :class:`numpy.ndarray` of int
            Last data index (inclusive) in each B-spline span.
        """
        nbkpt = self.bkpt_gpm.sum()
        if nbkpt < 2 * self.nord:
            warnings.warn(f'Order ({self.nord}) too low for {nbkpt} breakpoints.')
            return None, None, None

        _P = self.P if P is None else P
        _npoly = self.npoly if npoly is None else npoly

        nx = x.size
        n = nbkpt - self.nord
        lower = np.zeros(n - self.nord + 1, dtype=int)
        upper = np.zeros(n - self.nord + 1, dtype=int) - 1

        indx = type(self)._find_spans(x, self.breakpoints[self.bkpt_gpm], self.nord)
        B = self._bspline_basis(x, indx)  # (N, nord)

        aa = self._uniq(indx)
        upper[indx[aa] - self.nord + 1] = aa
        rindx = indx[::-1]
        bb = self._uniq(rindx)
        lower[rindx[bb] - self.nord + 1] = nx - bb - 1

        if lazy:
            return _OuterProductDesign(B, _P), lower, upper

        # Vectorised outer product; reshape returns a view (no copy)
        A_3d = B[:, :, np.newaxis] * _P[:, np.newaxis, :]   # (N, nord, npoly)
        A = A_3d.reshape(nx, self.nord * _npoly)              # (N, bw)

        return A, lower, upper

    def _evaluate_model(self, A, lower, upper, coeff=None, npoly=None):
        r"""
        Evaluate the fitted 2D B-spline model.

        For each active span ``k``, computes:

        .. math::

            \hat{y}[\mathtt{sl}]
            = \sum_{ii, jj} A[\mathtt{sl}, ii \cdot \mathtt{npoly}+jj]
              \cdot \mathtt{coeff}[k+ii, jj]

        implemented via ``einsum`` (no ``flatten``):

        .. code-block:: python

            yfit[sl] = np.einsum('nij,ij->n',
                                 A[sl, :].reshape(-1, nord, npoly),
                                 coeff[k:k+nord, :])

        The ``reshape`` call produces a *view* (no memory copy) because ``A`` is a
        contiguous C-order array.  For an :class:`_OuterProductDesign`, the
        same sum is computed as ``((B[sl] @ coeff[k:k+nord, :]) * P[sl]).sum(1)``,
        which avoids building the rows of ``A`` (several times faster).

        Parameters
        ----------
        A : :class:`numpy.ndarray` or :class:`_OuterProductDesign`, shape (N, bw)
            Design matrix with ``bw = nord * npoly``.
        lower : :class:`numpy.ndarray` of int
            First data index (inclusive) in each span.
        upper : :class:`numpy.ndarray` of int
            Last data index (inclusive) in each span.
        coeff : :class:`numpy.ndarray` or None, optional
            Coefficient array of shape ``(nc, npoly)``.  Falls back to
            :attr:`coeff` when ``None``.
        npoly : int or None, optional
            Number of polynomial terms, used for the ``einsum`` reshape.
            Falls back to :attr:`npoly` when ``None``.

        Returns
        -------
        :class:`numpy.ndarray`, shape (N,)
            Fitted model values.
        """
        _coeff = self.coeff if coeff is None else coeff
        _npoly = self.npoly if npoly is None else npoly

        n = int(self.bkpt_gpm.sum()) - self.nord
        coeffbk = self.bkpt_gpm[self.nord:].nonzero()[0]
        goodcoeff = _coeff[coeffbk, :]  # (nn, npoly)

        lazy = isinstance(A, _OuterProductDesign)
        nspan = n - self.nord + 1
        npts = A.shape[0]
        yfit = np.zeros(npts, dtype=float)
        if nspan <= 0:
            return yfit

        # Evaluate all spans at once if there are few points per span.  The limit is
        # empirical and only affects the execution time.
        if lazy and npts < 64 * nspan:
            span = _contiguous_span_indices(lower[:nspan], upper[:nspan], npts)
            if span is not None:
                chunk = 65536
                offs = np.arange(self.nord)
                for start in range(0, npts, chunk):
                    sl = slice(start, start + chunk)
                    c_n = goodcoeff[span[sl,np.newaxis] + offs,:]
                    tmp = np.einsum('ni,nij->nj', A.B[sl], c_n)
                    yfit[sl] = np.einsum('nj,nj->n', tmp, A.P[sl])
                return yfit

        for k in range(nspan):
            if lower[k] <= upper[k]:
                sl = slice(lower[k], upper[k] + 1)
                if lazy:
                    # sum_ij B[n,i] P[n,j] coeff[i,j] without forming the
                    # (n, nord*npoly) outer product
                    yfit[sl] = np.einsum('nj,nj->n', A.B[sl] @ goodcoeff[k:k + self.nord, :],
                                         A.P[sl])
                    continue
                # reshape is a view (A is C-contiguous); coeff slice is (nord, npoly)
                yfit[sl] = np.einsum(
                    'nij,ij->n',
                    A[sl, :].reshape(-1, self.nord, _npoly),
                    goodcoeff[k:k + self.nord, :],
                )
        return yfit

    def _update_coefficients(self, sol, chol, goodbk_idx):
        """
        Store 2D solution coefficients and Cholesky diagonal.

        The solution vector ``sol`` is ordered with polynomial index fastest:
        ``sol[k * npoly + jj] = coeff[k, jj]``.  The C-order reshape
        ``sol.reshape(nn, npoly)`` recovers this without any Fortran-order
        tricks.

        Parameters
        ----------
        sol : :class:`numpy.ndarray`, shape (nfull,) = (nn * npoly,)
            Solution vector from :meth:`_solve_banded`.
        chol : :class:`numpy.ndarray`, shape (bw, nfull)
            Cholesky factor; ``chol[0, :]`` is the diagonal stored as :attr:`icoeff`.
        goodbk_idx : :class:`numpy.ndarray` of int
            Active breakpoint indices within the coefficient array.
        """
        nn = len(goodbk_idx)
        nfull = nn * self.npoly
        # C-order reshape: sol[k*npoly + jj] -> coeff_block[k, jj]
        self.coeff[goodbk_idx, :] = sol[:nfull].reshape(nn, self.npoly).astype(self.coeff.dtype)
        self.icoeff[goodbk_idx, :] = chol[0, :nfull].reshape(nn, self.npoly).astype(
            self.icoeff.dtype
        )

    def _resolve_basis(self, basis, npoly, xmin, xmax, x, basis_x):
        """
        Resolve the ``basis`` argument, update instance state, and return
        the computed ``P`` matrix and a flag indicating whether the design
        matrix must be recalculated.

        Validates array-valued ``basis`` against ``x`` and ``basis_x``, issues
        the ``'poly1'`` warning when appropriate, updates :attr:`npoly`,
        :attr:`funcname`, :attr:`xmin`, and :attr:`xmax`, invalidates the
        coefficient arrays when :attr:`npoly` changes, and always computes the
        polynomial basis matrix ``P`` from the resolved ``basis`` and
        ``basis_x``.

        Parameters
        ----------
        basis : str or :class:`numpy.ndarray`
            Polynomial basis specification; see :meth:`fit` for details.
        npoly : int
            Number of polynomial terms; ignored when ``basis`` is an array.
        xmin : float
            Lower normalisation bound; ignored when ``basis`` is an array.
        xmax : float
            Upper normalisation bound; ignored when ``basis`` is an array.
        x : :class:`numpy.ndarray`
            Independent variable; used only to validate the row count of an
            array-valued ``basis``.
        basis_x : :class:`numpy.ndarray` or None
            Second variable.  Required (non-``None``) when ``basis`` is a
            string; used to compute ``P`` via :meth:`_normalize_basis_x` and
            :meth:`_poly_basis`.  Optional (may be ``None``) when ``basis``
            is an array; the row count of the array is validated against
            ``x.size`` only.

        Returns
        -------
        P : :class:`numpy.ndarray`, shape (N, npoly), or None
            Polynomial basis matrix.  For a string ``basis``, ``None`` when
            ``recalculate`` is ``False``: the basis is only needed to rebuild
            the design matrix, so it is not computed when the cache is valid.
            Always a concrete array for an array-valued ``basis``.
        recalculate : bool
            ``True`` when the design matrix must be rebuilt.  For an
            array-valued ``basis``, ``False`` when the caller passes the same
            array object that was used to build the current cache and the cache
            is still valid; ``True`` otherwise.  For a string ``basis``,
            ``True`` when the polynomial family name, ``npoly``, or the
            normalisation bounds have changed, the cache is empty, or ``x`` or
            ``basis_x`` are not the arrays used to build the cache.
        """
        if isinstance(basis, np.ndarray):
            P = np.asarray(basis)
            # Fast path: same array object built the current cache and nothing
            # else has changed — no state updates or design-matrix rebuild needed.
            if (basis is self.P
                    and self._cached_design is not None
                    and x is self.x
                    and basis_x is self.basis_x):
                return P, False
            if P.ndim != 2:
                raise ValueError('basis array must be 2-D with shape (N, npoly).')
            if P.shape[0] != x.size:
                raise ValueError(
                    f'basis.shape[0] ({P.shape[0]}) != x.size ({x.size}).'
                )
            if basis_x is not None and P.shape[0] != basis_x.size:
                raise ValueError(
                    f'basis.shape[0] ({P.shape[0]}) != basis_x.size ({basis_x.size}).'
                )
            if P.shape[1] != self.npoly:
                self.coeff = self.icoeff = None
            self.npoly    = P.shape[1]
            self.funcname = None
            self.xmin     = None
            self.xmax     = None
            return P, True

        if basis_x is None:
            raise ValueError(
                "basis_x is required when basis is a string.  Pass a pre-built "
                "numpy.ndarray as basis to fit without a second variable."
            )
        if basis == 'poly1':
            warnings.warn(
                "basis='poly1' produces a polynomial with no constant term "
                "and may be ill-conditioned.  Consider using 'legendre' instead."
            )
        # Initialise normalisation bounds from data when not supplied; this
        # must happen here rather than in _normalize_basis_x so that the stored
        # xmin/xmax are available for later value() calls.
        xmin = basis_x.min() if xmin is None else xmin
        xmax = basis_x.max() if xmax is None else xmax
        recalculate = (
            basis != self.funcname
            or self._cached_design is None
            or x is not self.x
            or basis_x is not self.basis_x
            or npoly != self.npoly
            or xmin != self.xmin
            or xmax != self.xmax
        )
        if npoly != self.npoly:
            self.coeff = self.icoeff = None   # force reallocation on npoly change
        self.npoly    = npoly
        self.funcname = basis
        self.xmin     = xmin
        self.xmax     = xmax
        # The basis is only needed to rebuild the design matrix.  When the
        # cached design matrix is still valid (e.g., on every rejection
        # iteration of an iterative fit), skip building a new (N, npoly) basis.
        if not recalculate:
            return None, False
        return self._poly_basis(self._normalize_basis_x(basis_x)), True

    # ------------------------------------------------------------------
    # Public API — overrides with optional basis_x
    # ------------------------------------------------------------------

    def fit(
        self, x, y, ivar=None, basis='legendre', npoly=1, basis_x=None, xmin=None, xmax=None,
        reset_knots=False
    ):
        """
        Fit a weighted least-squares 2D B-spline.

        .. note::

            Both ``x`` and ``basis_x`` (when provided) must be **sorted in
            ascending order by the same permutation** before being passed to
            this method.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable (sorted ascending).
        y : :class:`numpy.ndarray`
            Dependent variable.
        ivar : :class:`numpy.ndarray`, optional
            Inverse variance of ``y``.  Zero entries are effectively masked.
            If not provided, uniform unit weights are used.
        basis : str or :class:`numpy.ndarray`, optional
            Polynomial basis specification.  When a string, one of
            ``'legendre'`` (default), ``'chebyshev'``, ``'poly'``, or
            ``'poly1'``; ``basis_x`` must be provided.  When a 2-D
            :class:`numpy.ndarray` of shape ``(N, k)``, it is used directly
            as the pre-built polynomial basis ``P``; in this case ``npoly``,
            ``xmin``, ``xmax``, and ``basis_x`` are all ignored and ``npoly``
            is derived from ``basis.shape[1]``.
        npoly : int, optional
            Number of polynomial terms; ignored when ``basis`` is an array.
        basis_x : :class:`numpy.ndarray` or None, optional
            Second variable.  Required when ``basis`` is a string (e.g.
            ``'legendre'``); must be statistically independent of ``x`` (see
            class-level warning).  May be ``None`` when ``basis`` is a
            pre-built :class:`numpy.ndarray`, in which case the polynomial
            basis is used directly without any normalisation.
        xmin : float, optional
            Minimum value of ``basis_x`` for normalisation; ignored when
            ``basis`` is an array.
        xmax : float, optional
            Maximum value of ``basis_x`` for normalisation; ignored when
            ``basis`` is an array.
        reset_knots : bool, optional
            Regardless of any existing breakpoints, reset the breakpoints using
            :attr:`knots` and ``x``.

        Returns
        -------
        err : int
            0 on success; -1 if breakpoints were masked; -2 on failure.
        yfit : :class:`numpy.ndarray`
            Fitted model at ``x``.
        """
        # Breakpoints must be established before _resolve_basis (which checks
        # the design-matrix cache) and before reset_coeff (which reads
        # breakpoints.size to allocate the coefficient arrays).
        if reset_knots or self.breakpoints is None:
            self.reset_knots(x, required=True)

        # Resolve the polynomial basis; updates self.npoly, funcname, xmin,
        # and xmax.  Must follow reset_knots so the cache-empty state is
        # visible when determining whether to recalculate the design matrix.
        P, recalculate = self._resolve_basis(basis, npoly, xmin, xmax, x, basis_x)

        # Build or retrieve the cached design matrix.  Must follow
        # _resolve_basis, which set self.P and the recalculate flag.
        if recalculate:
            self.P = P
            self._cached_design = self._build_design_matrix(x, lazy=True)
            self.x  = x
            self.basis_x = basis_x
        A, lower, upper = self._cached_design
        if A is None:
            self.yfit = np.zeros(y.shape, dtype=float)
            return -2, self.yfit

        # Count active breakpoints and exit early if too few to support a fit.
        goodbk = self.bkpt_gpm[self.nord:]
        nn = goodbk.sum()
        if nn < self.nord:
            self.yfit = np.zeros(y.shape, dtype=float)
            return -2, self.yfit

        # Allocate coefficient arrays when needed.  Must follow reset_knots
        # (which nulls coeff on a knot reset) and _resolve_basis (which sets
        # self.npoly, required by reset_coeff).
        if self.coeff is None or self.icoeff is None:
            self.reset_coeff()

        # Assemble and solve the banded normal equations.
        alpha, beta = self._assemble_normal_equations(A, y, lower, upper, w=ivar)
        nfull = self._poly_scale(nn)
        mininf = 1.0e-10 * (y.size if ivar is None else ivar.sum()) / nfull
        sol, chol, bad_cols = self._solve_banded(alpha, beta, mininf)

        self.yfit = self._evaluate_model(A, lower, upper)
        if bad_cols[0] != -1:
            return self._mask_breakpoints(bad_cols), self.yfit

        goodbk_idx = goodbk.nonzero()[0]
        self._update_coefficients(sol, chol, goodbk_idx)
        self.yfit = self._evaluate_model(A, lower, upper)
        return 0, self.yfit

    def value(self, x, basis=None, basis_x=None, xmin=None, xmax=None, coeff=None):
        """
        Evaluate the fitted 2D B-spline at arbitrary ``(x, basis_x)`` positions.

        Parameters
        ----------
        x : :class:`numpy.ndarray`
            Independent variable.
        basis : str or :class:`numpy.ndarray` or None, optional
            Polynomial basis for evaluation.  When ``None`` (default), the
            basis is recomputed from ``basis_x`` using the stored
            :attr:`funcname`, :attr:`xmin`, and :attr:`xmax`; a
            :class:`ValueError` is raised if :attr:`funcname` is ``None``
            (i.e., the fit used a pre-built array) or if ``basis_x`` is
            ``None``.  When a :obj:`str` — one of ``'legendre'``,
            ``'chebyshev'``, ``'poly'``, or ``'poly1'`` — the named
            polynomial family is evaluated using ``basis_x`` with
            normalisation bounds ``xmin`` / ``xmax`` (each falls back to
            the corresponding stored attribute when ``None``).  When a
            :class:`numpy.ndarray` of shape ``(N, npoly_eval)``, it is
            used directly as the basis matrix; ``npoly_eval`` may differ
            from :attr:`npoly` when ``coeff`` is supplied.
        basis_x : :class:`numpy.ndarray` or None, optional
            Second variable.  Required when ``basis`` is ``None`` and the
            fit used a named polynomial (e.g. ``'legendre'``), or when
            ``basis`` is a string.
        xmin : float or None, optional
            Lower normalisation bound override for the second variable.
            Only used when ``basis`` is a string; falls back to
            :attr:`xmin` when ``None``.
        xmax : float or None, optional
            Upper normalisation bound override for the second variable.
            Only used when ``basis`` is a string; falls back to
            :attr:`xmax` when ``None``.
        coeff : :class:`numpy.ndarray` or None, optional
            Coefficient array of shape ``(nc, npoly_eval)`` used in place
            of :attr:`coeff` for this evaluation.  When ``None`` (default),
            :attr:`coeff` is used and ``npoly_eval`` equals :attr:`npoly`.
            The column count must match the second dimension of ``basis``
            when ``basis`` is an array.

        Returns
        -------
        yfit : :class:`numpy.ndarray`
            Fitted model values.
        mask : :class:`numpy.ndarray` of bool
            ``True`` where the evaluation is within the valid fitting range.
        """
        gpm = self._fit_gpm(x)

        # The cached yfit is valid only when no override kwargs are active and
        # the caller is passing the exact same training arrays back in.
        no_overrides = coeff is None and basis is None and xmin is None and xmax is None
        if x is self.x and basis_x is self.basis_x and no_overrides:
            return self.yfit, gpm

        xsort = x.argsort(kind='stable')

        # eval_npoly may differ from self.npoly when a subset of the fitted
        # coefficients is requested via coeff.
        eval_npoly = self.npoly if coeff is None else coeff.shape[1]

        if basis is None:
            if self.funcname is None:
                raise ValueError(
                    'The fit was performed with a pre-built basis array; '
                    'pass a basis array to value() for evaluation at new points.'
                )
            if basis_x is None:
                raise ValueError(
                    'basis_x is required to recompute the polynomial basis; '
                    'pass basis_x or supply a pre-built basis array.'
                )
            P_eval = self._poly_basis(
                self._normalize_basis_x(basis_x[xsort]),
                npoly=eval_npoly,
            )
        elif isinstance(basis, str):
            if basis_x is None:
                raise ValueError('basis_x is required when basis is a string.')
            # Resolve the normalisation bounds: use the caller-supplied values
            # when provided, otherwise fall back to the stored attributes.
            _xmin = xmin if xmin is not None else self.xmin
            _xmax = xmax if xmax is not None else self.xmax
            P_eval = self._poly_basis(
                self._normalize_basis_x(basis_x[xsort], xmin=_xmin, xmax=_xmax),
                funcname=basis, npoly=eval_npoly,
            )
        elif isinstance(basis, np.ndarray):
            basis = np.asarray(basis)
            if basis.shape != (x.size, eval_npoly):
                raise ValueError(
                    f'basis shape {basis.shape} is incompatible with '
                    f'(x.size={x.size}, npoly_eval={eval_npoly}).'
                )
            P_eval = basis[xsort]
        else:
            raise TypeError('basis must be None, a str, or a numpy.ndarray.')

        # Pass P_eval, eval_npoly, and the optional coeff override directly to
        # the private methods so that no instance attributes need to be mutated.
        A, lower, upper = self._build_design_matrix(x[xsort], P=P_eval, npoly=eval_npoly,
                                                    lazy=True)
        yfit = self._evaluate_model(A, lower, upper, coeff=coeff, npoly=eval_npoly)

        return yfit[np.argsort(xsort, kind='stable')], gpm

    def reset_coeff(self):
        """
        Reset coefficient arrays to zero.

        Does *not* reset the breakpoints or mask.  Does *not* invalidate the
        design matrix cache (breakpoints have not changed).
        """
        if self.npoly is None:
            raise ValueError(
                'npoly is not set; call fit() before calling reset_coeff() directly.'
            )
        nc = self.breakpoints.size - self.nord
        self.coeff = np.zeros((nc, self.npoly), dtype=float)
        self.icoeff = np.zeros((nc, self.npoly), dtype=float)

    def copy(self):
        """
        Return a deep copy of this :class:`BSpline2D` instance.

        Returns
        -------
        BSpline2D
            A new instance with copies of all stored arrays.

        Notes
        -----
        :attr:`P` is deep-copied, so the copy's :attr:`P` is a distinct object
        from both the original's :attr:`P` and any ``basis`` array previously
        passed to :meth:`fit`.  The first :meth:`fit` call on the copy that
        supplies an array ``basis`` will therefore always rebuild the design
        matrix, regardless of whether that array was used with the original.
        """
        new = BSpline2D.__new__(BSpline2D)
        new.nord = self.nord
        new.npoly = self.npoly
        new.knots = self.knots.copy()
        new.bkpt_gpm = np.copy(self.bkpt_gpm)
        new.coeff = np.copy(self.coeff)
        new.icoeff = np.copy(self.icoeff)
        new.x = self.x
        new.basis_x = self.basis_x
        new.yfit = None if self.yfit is None else np.copy(self.yfit)
        new.xmin = self.xmin
        new.xmax = self.xmax
        new.funcname = self.funcname
        new.P = None if self.P is None else np.copy(self.P)
        new._cached_design = None
        return new
