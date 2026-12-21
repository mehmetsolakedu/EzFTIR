"""Explicit, traceable descriptive FTIR spectral analysis engine.

Design principles (aligned with OneShot TGA):
- No silent reordering, gap-filling, interpolation, clamping, or unit guessing.
- Supports both standard decreasing (4000 -> 400 cm-1) and increasing wavenumber grids.
- Explicit %T <-> Absorbance conversion; non-positive transmittance points become None
  and are never silently clamped.
- Transparent baseline correction (none, linear, rubberband convex hull, Eilers-Boelens
  AsLS solved via exact O(N) banded pentadiagonal LDL^T factorization with residual check).
- Coordinate-aware local polynomial smoothing and 1st/2nd derivatives via reorthogonalized
  modified Gram-Schmidt QR on actual wavenumber coordinates (with condition and roundoff guards).
- Strict interior peak detection with exact topographic prominence, linear-interpolated FWHM
  (never extrapolated), chord-subtracted and zero-referenced band areas, and flat-tie reporting.
- Rule-based bilingual (EN/TR) descriptive findings; zero chemical assignment claims; zero LLMs.
"""
import hashlib
import json
import math
from typing import Any, Dict, List, Optional, Tuple

from . import ENGINE_NAME, VERSION
from .biomass_kb import (
    DEFAULT_KB_PROFILE,
    DEFAULT_KB_TOLERANCE_CM1,
    MAX_KB_TOLERANCE_CM1,
    MIN_KB_TOLERANCE_CM1,
    VALID_SAMPLING_MODES,
    evaluate_biomass_kb,
    load_kb,
    valid_kb_profiles,
)
from .readers import VALID_X_UNITS, VALID_Y_MODES

QUADRATIC_CONDITION_LIMIT = 1.0 / math.sqrt(math.ulp(1.0))
DEFAULT_ASLS_LAMBDA = 1e6
DEFAULT_ASLS_MAX_ITER = 15
VALID_WINDOWS = (1, 5, 11, 15, 21)
VALID_POLY_ORDERS = (2, 3)
VALID_TARGET_Y_MODES = ("source", "absorbance", "transmittance_pct")
VALID_BASELINE_METHODS = ("none", "linear", "rubberband", "asls")


def _finite(value: Any) -> bool:
    return type(value) in (int, float) and math.isfinite(value)


def _msg(code: str, en: str, tr: str) -> Dict[str, str]:
    return {"code": code, "en": en, "tr": tr}


# ---------------------------------------------------------------------------
# 1. Nonuniform 3-point Lagrange 1st & 2nd derivatives with roundoff guards
# ---------------------------------------------------------------------------
def _raw_derivatives_with_guards(
    x: List[float], y: List[float]
) -> Tuple[List[Optional[float]], List[Optional[float]], List[float], List[float], int]:
    """Exact 3-point Lagrange 1st and 2nd derivatives on unequal monotonic grids.

    Works identically for strictly increasing (h0>0, h1>0) and strictly decreasing
    (h0<0, h1<0) wavenumber axes, returning dy/d(wn) and d^2y/d(wn)^2 with standard
    mathematical sign with respect to increasing wavenumber.
    """
    n = len(x)
    d1: List[Optional[float]] = [None] * n
    d2: List[Optional[float]] = [None] * n
    g1: List[float] = [0.0] * n
    g2: List[float] = [0.0] * n
    unavailable = 0

    for i in range(1, n - 1):
        h0 = x[i] - x[i - 1]
        h1 = x[i + 1] - x[i]
        span = h0 + h1
        if not ((h0 > 0 and h1 > 0) or (h0 < 0 and h1 < 0)):
            unavailable += 1
            continue
        if not all(math.isfinite(v) for v in (h0, h1, span)) or span == 0:
            unavailable += 1
            continue
        slope_left = (y[i] - y[i - 1]) / h0
        slope_right = (y[i + 1] - y[i]) / h1
        first = (h1 * slope_left + h0 * slope_right) / span
        second = 2.0 * (slope_right - slope_left) / span

        local_scale = 128.0 * math.ulp(1.0) * max(1.0, abs(y[i - 1]), abs(y[i]), abs(y[i + 1]))
        ah0, ah1, aspan = abs(h0), abs(h1), abs(span)
        guard1 = max(local_scale * (ah1 / aspan) / ah0, local_scale * (ah0 / aspan) / ah1)
        # L1 norm of 2nd-derivative weights [-2/(h0*h1), 2/(h0*span), 2/(h1*span)] is 4/(|h0|*|h1|).
        guard2 = (local_scale * 4.0 / ah0) / ah1

        if not all(math.isfinite(v) for v in (first, second, guard1, guard2)):
            unavailable += 1
            continue
        d1[i] = first
        d2[i] = second
        g1[i] = guard1
        g2[i] = guard2

    return d1, d2, g1, g2, unavailable


# ---------------------------------------------------------------------------
# 2. Coordinate-aware local polynomial QR smoothing & 1st/2nd derivatives
# ---------------------------------------------------------------------------
def _polynomial_window(
    x: List[float], y: List[float], center: int, half: int, degree: int
) -> Optional[Tuple[float, float, float, float, float, float, float]]:
    """Fit y = sum_{k=0}^{degree} a_k u^k, u = (x - x_center) / scale via reorthogonalized MGS QR.

    Returns (fitted_y, d1, d2, cond_inf, guard_y, guard_d1, guard_d2) or None if ill-conditioned.
    """
    start, end = center - half, center + half + 1
    offsets = [val - x[center] for val in x[start:end]]
    scale = max(abs(val) for val in offsets)
    if not math.isfinite(scale) or scale <= 0:
        return None
    u = [val / scale for val in offsets]
    m = len(u)
    p = degree + 1

    columns: List[List[float]] = [[1.0] * m]
    for power in range(1, p):
        prev = columns[-1]
        columns.append([a * b for a, b in zip(prev, u)])

    q: List[List[float]] = []
    r: List[List[float]] = [[0.0] * p for _ in range(p)]
    for col_idx, col_vals in enumerate(columns):
        v = list(col_vals)
        for _ in range(2):  # Reorthogonalized modified Gram-Schmidt
            for prev_idx, basis in enumerate(q):
                proj = math.fsum(a * b for a, b in zip(basis, v))
                r[prev_idx][col_idx] += proj
                v = [a - proj * b for a, b in zip(v, basis)]
        norm = math.sqrt(math.fsum(val * val for val in v))
        if not math.isfinite(norm) or norm <= math.ulp(1.0) * math.sqrt(m):
            return None
        r[col_idx][col_idx] = norm
        q.append([val / norm for val in v])

    # Exact back-substitution for R^{-1}
    inv_r = [[0.0] * p for _ in range(p)]
    for col_idx in range(p):
        for row_idx in range(p - 1, -1, -1):
            rhs = (1.0 if row_idx == col_idx else 0.0) - math.fsum(
                r[row_idx][k] * inv_r[k][col_idx] for k in range(row_idx + 1, p)
            )
            inv_r[row_idx][col_idx] = rhs / r[row_idx][row_idx]

    r_norm = max(math.fsum(abs(val) for val in row) for row in r)
    inv_norm = max(math.fsum(abs(val) for val in row) for row in inv_r)
    condition = r_norm * inv_norm
    if not math.isfinite(condition) or condition > QUADRATIC_CONDITION_LIMIT:
        return None

    y_abs_max = max(1.0, max(abs(val) for val in y[start:end]))
    base_eps = 64.0 * math.ulp(1.0) * y_abs_max

    w0 = [math.fsum(inv_r[0][k] * q[k][j] for k in range(p)) for j in range(m)]
    w1 = [math.fsum(inv_r[1][k] * q[k][j] for k in range(p)) / scale for j in range(m)]
    w2 = [2.0 * math.fsum(inv_r[2][k] * q[k][j] for k in range(p)) / (scale * scale) for j in range(m)]

    guard_y = base_eps * math.fsum(abs(val) for val in w0)
    guard_d1 = base_eps * math.fsum(abs(val) for val in w1)
    guard_d2 = base_eps * math.fsum(abs(val) for val in w2)
    if not all(math.isfinite(v) for v in (guard_y, guard_d1, guard_d2)):
        return None

    diffs = [val - y[center] for val in y[start:end]]
    y_scale = max(abs(val) for val in diffs)
    if not math.isfinite(y_scale):
        return None
    if y_scale == 0.0:
        return y[center], 0.0, 0.0, condition, guard_y, guard_d1, guard_d2

    scaled_y = [val / y_scale for val in diffs]
    projected = [math.fsum(a * b for a, b in zip(basis, scaled_y)) for basis in q]
    coefs = [math.fsum(a * b for a, b in zip(row, projected)) for row in inv_r]

    fitted = y[center] + coefs[0] * y_scale
    d1_val = coefs[1] * y_scale / scale
    d2_val = 2.0 * coefs[2] * y_scale / (scale * scale)
    if not all(math.isfinite(v) for v in (fitted, d1_val, d2_val)):
        return None
    return fitted, d1_val, d2_val, condition, guard_y, guard_d1, guard_d2


def local_polynomial_filter(
    x: List[float], y: List[float], window: int, degree: int = 2
) -> Tuple[
    List[Optional[float]],
    List[Optional[float]],
    List[Optional[float]],
    List[float],
    List[float],
    List[float],
    Dict[str, Any],
]:
    """Coordinate-aware centered local polynomial filter & direct 1st/2nd derivatives."""
    n = len(y)
    smoothed: List[Optional[float]] = [None] * n
    d1: List[Optional[float]] = [None] * n
    d2: List[Optional[float]] = [None] * n
    gy: List[float] = [0.0] * n
    g1: List[float] = [0.0] * n
    g2: List[float] = [0.0] * n
    half = window // 2
    failures = 0
    overshoots = 0
    max_cond = 0.0

    for i in range(half, n - half):
        fit = _polynomial_window(x, y, i, half, degree)
        if fit is None:
            failures += 1
            continue
        fitted, first, second, cond, guard_y, guard_d1, guard_d2 = fit
        smoothed[i] = fitted
        gy[i] = guard_y
        if cond > max_cond:
            max_cond = cond
        local = y[i - half : i + half + 1]
        tol = 64.0 * math.ulp(max(1.0, max(abs(val) for val in local)))
        if fitted < min(local) - tol or fitted > max(local) + tol:
            overshoots += 1
        d1[i] = first
        d2[i] = second
        g1[i] = guard_d1
        g2[i] = guard_d2

    diag = {
        "fit_failure_count": failures,
        "overshoot_count": overshoots,
        "max_condition_estimate": max_cond if max_cond > 0.0 else None,
    }
    return smoothed, d1, d2, gy, g1, g2, diag


# ---------------------------------------------------------------------------
# 3. Baseline Correction (Linear, Rubberband Convex Hull, AsLS Pentadiagonal)
# ---------------------------------------------------------------------------
def _baseline_linear(x: List[float], y: List[float]) -> Tuple[List[float], Dict[str, Any]]:
    x0, x1 = x[0], x[-1]
    y0, y1 = y[0], y[-1]
    span = x1 - x0
    if span == 0:
        raise ValueError("Cannot compute linear baseline when start and end wavenumbers coincide.")
    base = [y0 + (y1 - y0) * (xi - x0) / span for xi in x]
    return base, {
        "anchor_wavenumbers_cm1": [x0, x1],
        "anchor_values": [y0, y1],
    }


def _baseline_rubberband(
    x: List[float], y: List[float], upper: bool = False
) -> Tuple[List[float], Dict[str, Any]]:
    """Exact Andrew's monotone chain lower (Absorbance) or upper (Transmittance) convex hull."""
    reversed_input = x[0] > x[-1]
    xs = list(reversed(x)) if reversed_input else list(x)
    ys = list(reversed(y)) if reversed_input else list(y)
    n = len(xs)

    hull: List[int] = []
    for i in range(n):
        while len(hull) >= 2:
            i0, i1 = hull[-2], hull[-1]
            cross = (xs[i1] - xs[i0]) * (ys[i] - ys[i0]) - (ys[i1] - ys[i0]) * (xs[i] - xs[i0])
            if (not upper and cross <= 0.0) or (upper and cross >= 0.0):
                hull.pop()
            else:
                break
        hull.append(i)

    base_asc = [0.0] * n
    for seg in range(len(hull) - 1):
        a, b = hull[seg], hull[seg + 1]
        xa, xb = xs[a], xs[b]
        ya, yb = ys[a], ys[b]
        dx = xb - xa
        base_asc[a] = ya
        for k in range(a + 1, b):
            base_asc[k] = ya + (yb - ya) * (xs[k] - xa) / dx
    base_asc[hull[-1]] = ys[hull[-1]]

    base = list(reversed(base_asc)) if reversed_input else base_asc
    hull_wns = [xs[idx] for idx in hull]
    if reversed_input:
        hull_wns.reverse()
    return base, {
        "hull_type": "upper_convex_hull" if upper else "lower_convex_hull",
        "hull_vertex_count": len(hull_wns),
        "hull_wavenumbers_cm1": hull_wns,
    }


def _build_asls_penalty(
    n: int,
    lam: float,
    x: Optional[List[float]] = None,
) -> Tuple[List[float], List[float], List[float], Optional[List[float]]]:
    """Precompute the constant symmetric pentadiagonal Sobolev-H^2 (or uniform) penalty matrix once."""
    a_pen = [0.0] * n
    b_pen = [0.0] * n
    c_pen = [0.0] * n

    use_x = False
    if x is not None and len(x) == n:
        hs = [abs(x[i + 1] - x[i]) for i in range(n - 1)]
        h_ref = abs(x[-1] - x[0]) / float(n - 1) if abs(x[-1] - x[0]) > 0.0 else 1.0
        if h_ref > 0.0 and all(h > 0.0 for h in hs):
            use_x = True

    if use_x:
        h_data = (
            [hs[0] / h_ref]
            + [0.5 * (hs[i - 1] + hs[i]) / h_ref for i in range(1, n - 1)]
            + [hs[-1] / h_ref]
        )
        lam_phys = lam * (h_ref ** 3)
        for i in range(1, n - 1):
            hm = hs[i - 1]
            hp = hs[i]
            s = hm + hp
            wt = lam_phys * (0.5 * s)
            c_m = 2.0 / (s * hm)
            c_0 = -2.0 / (hm * hp)
            c_p = 2.0 / (s * hp)
            a_pen[i - 1] += wt * c_m * c_m
            a_pen[i] += wt * c_0 * c_0
            a_pen[i + 1] += wt * c_p * c_p
            b_pen[i] += wt * c_m * c_0
            b_pen[i + 1] += wt * c_0 * c_p
            c_pen[i + 1] += wt * c_m * c_p
        return a_pen, b_pen, c_pen, h_data

    for i in range(n):
        if i == 0 or i == n - 1:
            diag_m = 1.0
        elif i == 1 or i == n - 2:
            diag_m = 5.0
        else:
            diag_m = 6.0
        a_pen[i] = lam * diag_m
        if i >= 1:
            b_pen[i] = lam * (-2.0 if (i == 1 or i == n - 1) else -4.0)
        if i >= 2:
            c_pen[i] = lam
    return a_pen, b_pen, c_pen, None


def _solve_pentadiagonal_asls(
    weights: List[float],
    y: List[float],
    lam: float,
    x: Optional[List[float]] = None,
    _precomp: Optional[Tuple[List[float], List[float], List[float], Optional[List[float]]]] = None,
    check_residual: bool = True,
) -> Tuple[List[float], float]:
    """Solve symmetric positive-definite pentadiagonal AsLS system via O(N) banded LDL^T.

    When wavenumber coordinates `x` are supplied, solves the continuous Sobolev-H^2
    coordinate-consistent divided-difference system:
        (W_tilde + lam * h_ref^3 * D_{2,nu}^T H_int D_{2,nu}) z = W_tilde y
    with H_0 = h_0, H_{n-1} = h_{n-2}, H_i = (h_{i-1}+h_i)/2 and h_ref = |x[-1]-x[0]|/(n-1).
    Reduces identically to Eilers-Boelens uniform [1,-2,1] on equal-step grids while
    remaining strictly symmetric, pentadiagonal, and SPD on non-uniform (e.g., um->cm-1) grids.
    """
    n = len(y)
    if n < 5:
        raise ValueError("AsLS requires at least 5 points.")

    # Canonical ascending orientation guarantees bit-exact ascending/descending invariance
    if _precomp is None and x is not None and len(x) == n and x[0] > x[-1]:
        z_rev, rel_res = _solve_pentadiagonal_asls(
            list(reversed(weights)),
            list(reversed(y)),
            lam,
            list(reversed(x)),
            check_residual=check_residual,
        )
        return list(reversed(z_rev)), rel_res

    a_pen, b, c, h_data = _precomp if _precomp is not None else _build_asls_penalty(n, lam, x=x)

    if h_data is not None:
        a = [weights[i] * h_data[i] + a_pen[i] for i in range(n)]
        rhs = [weights[i] * h_data[i] * y[i] for i in range(n)]
    else:
        a = [weights[i] + a_pen[i] for i in range(n)]
        rhs = [weights[i] * y[i] for i in range(n)]

    # Banded LDL^T factorization
    d = [0.0] * n
    l1 = [0.0] * n
    l2 = [0.0] * n

    d0 = a[0]
    if not math.isfinite(d0) or d0 <= 0.0:
        raise ValueError("AsLS matrix factorization failed at pivot 0.")
    d[0] = d0

    l1_1 = b[1] / d0
    d1 = a[1] - l1_1 * l1_1 * d0
    if not math.isfinite(d1) or d1 <= 0.0:
        raise ValueError("AsLS matrix factorization failed at pivot 1.")
    l1[1] = l1_1
    d[1] = d1

    for i in range(2, n):
        d_im2 = d[i - 2]
        d_im1 = d[i - 1]
        l2_i = c[i] / d_im2
        l1_i = (b[i] - l2_i * d_im2 * l1[i - 1]) / d_im1
        d_i = a[i] - l1_i * l1_i * d_im1 - l2_i * l2_i * d_im2
        if not math.isfinite(d_i) or d_i <= 0.0:
            raise ValueError("AsLS matrix factorization became ill-conditioned at index %d." % i)
        l2[i] = l2_i
        l1[i] = l1_i
        d[i] = d_i

    # Forward solve L u = rhs
    u = [0.0] * n
    u[0] = rhs[0]
    u[1] = rhs[1] - l1[1] * u[0]
    for i in range(2, n):
        u[i] = rhs[i] - l1[i] * u[i - 1] - l2[i] * u[i - 2]

    # Backward solve D L^T z = u
    z = [0.0] * n
    z[n - 1] = u[n - 1] / d[n - 1]
    z[n - 2] = u[n - 2] / d[n - 2] - l1[n - 1] * z[n - 1]
    for i in range(n - 3, -1, -1):
        z[i] = u[i] / d[i] - l1[i + 1] * z[i + 1] - l2[i + 2] * z[i + 2]

    if not math.isfinite(z[0]) or not math.isfinite(z[-1]):
        raise ValueError("AsLS solver produced non-finite baseline values.")

    if not check_residual:
        return z, 0.0

    # Exact verification of linear system residual ||A z - rhs||_inf / (||rhs||_inf + 1)
    max_res = 0.0
    rhs_norm = max(1.0, max(abs(val) for val in rhs))
    for i in range(n):
        az = a[i] * z[i]
        if i >= 1:
            az += b[i] * z[i - 1]
        if i >= 2:
            az += c[i] * z[i - 2]
        if i + 1 < n:
            az += b[i + 1] * z[i + 1]
        if i + 2 < n:
            az += c[i + 2] * z[i + 2]
        err = abs(az - rhs[i])
        if err > max_res:
            max_res = err
    rel_res = max_res / rhs_norm
    return z, rel_res


def _baseline_asls(
    y: List[float],
    lam: float = DEFAULT_ASLS_LAMBDA,
    p: float = 0.01,
    max_iter: int = DEFAULT_ASLS_MAX_ITER,
    tol: float = 1e-6,
    upper: bool = False,
    x: Optional[List[float]] = None,
) -> Tuple[List[float], Dict[str, Any]]:
    """Eilers & Boelens (2005) AsLS with optional Sobolev-H^2 coordinate-consistent penalty."""
    n = len(y)
    # Canonical ascending orientation + single upfront penalty matrix assembly (3x faster IRLS)
    flip = bool(x is not None and len(x) == n and x[0] > x[-1])
    y_work = list(reversed(y)) if flip else y
    x_work = list(reversed(x)) if flip else x
    precomp = _build_asls_penalty(n, lam, x=x_work)

    weights = [1.0] * n
    y_scale = max(1.0, max(abs(val) for val in y_work))
    z = list(y_work)
    converged = False
    rel_change = float("inf")
    solver_rel_res = 0.0
    iterations_used = 0
    one_m_p = 1.0 - p

    for it in range(1, max_iter + 1):
        iterations_used = it
        z_new, _ = _solve_pentadiagonal_asls(
            weights, y_work, lam, _precomp=precomp, check_residual=False
        )
        if it > 1:
            rel_change = max(abs(a - b) for a, b in zip(z_new, z)) / y_scale
        z = z_new
        if upper:
            new_weights = [p if yi < zi else one_m_p for yi, zi in zip(y_work, z)]
        else:
            new_weights = [p if yi > zi else one_m_p for yi, zi in zip(y_work, z)]
        if it > 1 and (new_weights == weights or rel_change <= tol):
            converged = True
            break
        weights = new_weights

    # Verify exact linear system residual on final converged system
    a_pen, b_pen, c_pen, h_data = precomp
    if h_data is not None:
        a_fin = [weights[i] * h_data[i] + a_pen[i] for i in range(n)]
        rhs_fin = [weights[i] * h_data[i] * y_work[i] for i in range(n)]
    else:
        a_fin = [weights[i] + a_pen[i] for i in range(n)]
        rhs_fin = [weights[i] * y_work[i] for i in range(n)]
    max_res = 0.0
    rhs_norm = max(1.0, max(abs(val) for val in rhs_fin))
    for i in range(n):
        az = a_fin[i] * z[i]
        if i >= 1:
            az += b_pen[i] * z[i - 1]
        if i >= 2:
            az += c_pen[i] * z[i - 2]
        if i + 1 < n:
            az += b_pen[i + 1] * z[i + 1]
        if i + 2 < n:
            az += c_pen[i + 2] * z[i + 2]
        err = abs(az - rhs_fin[i])
        if err > max_res:
            max_res = err
    solver_rel_res = max_res / rhs_norm
    if not all(math.isfinite(val) for val in z) or solver_rel_res > 1e-3:
        raise ValueError(
            "AsLS linear solver residual (%.2e) exceeded numerical tolerance; "
            "reduce lambda or check spectrum scale." % solver_rel_res
        )

    if flip:
        z = list(reversed(z))

    return z, {
        "lambda": lam,
        "p": p,
        "max_iter": max_iter,
        "iterations_used": iterations_used,
        "converged": converged,
        "final_relative_change": rel_change if math.isfinite(rel_change) else None,
        "solver_relative_residual": solver_rel_res,
        "polarity": "upper_envelope_transmittance" if upper else "lower_envelope_absorbance",
    }


# ---------------------------------------------------------------------------
# 4. Strict Peak Detection, Topographic Prominence, FWHM & Integrated Areas
# ---------------------------------------------------------------------------
def _estimate_signal_scale_and_noise(
    values: List[Optional[float]],
) -> Tuple[float, float, float, float]:
    """Estimate (y_span, zero_diff_frac, quantization_step, sigma_hf) on finite points."""
    fin = [v for v in values if v is not None and math.isfinite(v)]
    n = len(fin)
    if n < 5:
        return 0.0, 0.0, 0.0, 0.0
    y_span = max(fin) - min(fin)
    d1_abs = [abs(fin[i + 1] - fin[i]) for i in range(n - 1)]
    zero_diff_frac = sum(1 for v in d1_abs if v <= 1e-12) / (n - 1)
    q_step = 0.0
    if zero_diff_frac >= 0.15:
        nz_d1 = sorted(v for v in d1_abs if v > 1e-12)
        if nz_d1:
            q_step = nz_d1[len(nz_d1) // 10]
    d2_abs = sorted(abs(fin[i + 2] - 2.0 * fin[i + 1] + fin[i]) for i in range(n - 2))
    # MAD of 2nd differences divided by sqrt(6): 1.4826 / sqrt(6) ~= 0.6053
    sigma_hf = 0.6053 * d2_abs[len(d2_abs) // 2]
    return y_span, zero_diff_frac, q_step, sigma_hf


def _detect_peaks(
    wn: List[float],
    active_y: List[Optional[float]],
    raw_y: List[float],
    baseline: List[Optional[float]],
    d2: List[Optional[float]],
    y_guards: List[float],
    peaks_up: bool,
    min_prominence: float,
    min_distance_cm1: float,
    max_peaks: int,
    working_y_mode: str,
    resolve_tied_plateaus: bool = False,
    quantization_step: float = 0.0,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Detect strict interior extrema with exact topographic prominence and linear-interpolated FWHM."""
    n = len(wn)
    sig: List[Optional[float]] = [
        None if v is None else (v if peaks_up else -v) for v in active_y
    ]
    finite_vals = [abs(v) for v in sig if v is not None]
    if len(finite_vals) < 3:
        return [], []

    sig_scale = max(1.0, max(finite_vals))
    base_tol = 64.0 * math.ulp(1.0) * sig_scale
    guards = [
        max(base_tol, y_guards[i] if y_guards[i] > 0 else 0.0)
        for i in range(n)
    ]

    strict_candidates: List[Tuple[int, int, int]] = []
    tied_spans: List[Dict[str, Any]] = []
    plateau_meta: Dict[int, List[float]] = {}

    i = 1
    while i < n - 1:
        v = sig[i]
        v_prev = sig[i - 1]
        v_next = sig[i + 1]
        if v is None or v_prev is None or v_next is None:
            i += 1
            continue
        left_tol = max(base_tol, guards[i] + guards[i - 1])
        right_tol = max(base_tol, guards[i] + guards[i + 1])

        if v - v_prev > left_tol and v - v_next > right_tol:
            strict_candidates.append((i, i, i))
            i += 1
            continue

        # Check for flat-top / tied plateau strictly above both surrounding shoulders
        if v - v_prev > left_tol and abs(v - v_next) <= right_tol:
            j = i + 1
            while j < n - 1 and sig[j] is not None and abs(sig[j] - v) <= max(base_tol, guards[i] + guards[j]):
                j += 1
            if j < n and sig[j] is not None and v - sig[j] > max(base_tol, guards[j - 1] + guards[j]):
                span_cm1 = sorted([wn[i], wn[j - 1]])
                if resolve_tied_plateaus and (span_cm1[1] - span_cm1[0]) <= 25.0:
                    mid = (i + j - 1) // 2
                    strict_candidates.append((mid, i, j - 1))
                    plateau_meta[mid] = span_cm1
                else:
                    tied_spans.append(
                        {
                            "start_index": i,
                            "end_index": j - 1,
                            "wavenumber_span_cm1": span_cm1,
                            "value": active_y[i],
                        }
                    )
            i = j
            continue

        i += 1

    # Compute exact topographic prominence & valley bases for each candidate
    enriched: List[Dict[str, Any]] = []
    for p, p_lo, p_hi in strict_candidates:
        hp = sig[p]
        assert hp is not None

        # Scan left from outside plateau until >= hp (canonical equal-height tie-break) or boundary / missing
        min_l = hp
        base_l = p_lo
        j = p_lo - 1
        while j >= 0 and sig[j] is not None:
            vj = sig[j]
            if vj >= hp:
                break
            if vj < min_l:
                min_l = vj
                base_l = j
            j -= 1

        # Scan right from outside plateau until > hp or boundary / missing
        min_r = hp
        base_r = p_hi
        j = p_hi + 1
        while j < n and sig[j] is not None:
            vj = sig[j]
            if vj > hp:
                break
            if vj < min_r:
                min_r = vj
                base_r = j
            j += 1

        ref_level = max(min_l, min_r)
        prom = hp - ref_level
        if prom < min_prominence or prom <= guards[p]:
            continue

        # When resolving quantized flat-topped bands after QR smoothing, center any peak sitting on an
        # SG edge-overshoot ripple (within 0.35 * q_step of a broad flat quantized crest <= 60 cm-1 wide).
        p_report = p
        if resolve_tied_plateaus and quantization_step > 0.0:
            crest_floor = hp - 0.35 * quantization_step
            lo_c = p
            while lo_c > base_l and sig[lo_c - 1] is not None and sig[lo_c - 1] >= crest_floor:
                lo_c -= 1
            hi_c = p
            while hi_c < base_r and sig[hi_c + 1] is not None and sig[hi_c + 1] >= crest_floor:
                hi_c += 1
            if hi_c - lo_c >= 2 and abs(wn[hi_c] - wn[lo_c]) <= 60.0:
                p_report = (lo_c + hi_c) // 2

        # Exact half-prominence crossings inside [base_l, base_r] — NEVER extrapolate
        half_level = hp - 0.5 * prom
        left_half_wn: Optional[float] = None
        for k in range(p, base_l, -1):
            yk = sig[k]
            yk1 = sig[k - 1]
            if yk is None or yk1 is None:
                break
            if yk >= half_level >= yk1 and yk != yk1:
                frac = (half_level - yk) / (yk1 - yk)
                left_half_wn = wn[k] + frac * (wn[k - 1] - wn[k])
                break

        right_half_wn: Optional[float] = None
        for k in range(p, base_r):
            yk = sig[k]
            yk1 = sig[k + 1]
            if yk is None or yk1 is None:
                break
            if yk >= half_level >= yk1 and yk != yk1:
                frac = (half_level - yk) / (yk1 - yk)
                right_half_wn = wn[k] + frac * (wn[k + 1] - wn[k])
                break

        fwhm: Optional[float] = None
        if left_half_wn is not None and right_half_wn is not None:
            fwhm = abs(right_half_wn - left_half_wn)

        # Diagnostic 3-point parabolic vertex (does NOT replace discrete wn[p])
        parabolic_wn: Optional[float] = None
        if 0 < p < n - 1 and sig[p - 1] is not None and sig[p + 1] is not None:
            x0, x1, x2 = wn[p - 1], wn[p], wn[p + 1]
            y0, y1, y2 = sig[p - 1], sig[p], sig[p + 1]
            denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
            if denom != 0:
                a_coef = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
                b_coef = (
                    x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)
                ) / denom
                if a_coef < 0 and math.isfinite(b_coef / (-2.0 * a_coef)):
                    vx = -b_coef / (2.0 * a_coef)
                    lo_x, hi_x = min(x0, x2), max(x0, x2)
                    if lo_x <= vx <= hi_x:
                        parabolic_wn = vx

        # Trapezoidal integration between base_l and base_r (positive d_wn; exact positive-part above chord)
        area_above_chord: Optional[float] = None
        area_above_zero: Optional[float] = None
        if base_r > base_l and all(sig[k] is not None for k in range(base_l, base_r + 1)):
            xb_l, xb_r = wn[base_l], wn[base_r]
            yb_l, yb_r = sig[base_l], sig[base_r]
            span_b = xb_r - xb_l
            if span_b != 0:
                chord_acc = 0.0
                zero_acc = 0.0
                for k in range(base_l, base_r):
                    dx = abs(wn[k + 1] - wn[k])
                    yk = sig[k]
                    yk1 = sig[k + 1]
                    ck = yb_l + (yb_r - yb_l) * (wn[k] - xb_l) / span_b
                    ck1 = yb_l + (yb_r - yb_l) * (wn[k + 1] - xb_l) / span_b
                    d0 = yk - ck
                    d1 = yk1 - ck1
                    if d0 >= 0.0 and d1 >= 0.0:
                        chord_acc += 0.5 * (d0 + d1) * dx
                    elif d0 > 0.0 and d1 < 0.0:
                        chord_acc += 0.5 * d0 * dx * (d0 / (d0 - d1))
                    elif d0 < 0.0 and d1 > 0.0:
                        chord_acc += 0.5 * d1 * dx * (d1 / (d1 - d0))
                    zero_acc += 0.5 * (yk + yk1) * dx
                area_above_chord = chord_acc
                if working_y_mode == "absorbance":
                    area_above_zero = zero_acc

        base_lo_cm1 = min(wn[base_l], wn[base_r])
        base_hi_cm1 = max(wn[base_l], wn[base_r])
        peak_entry: Dict[str, Any] = {
            "index": p_report,
            "wavenumber_cm1": wn[p_report],
            "parabolic_vertex_cm1": parabolic_wn if p_report == p else None,
            "intensity": active_y[p_report],
            "raw_intensity": raw_y[p_report],
            "baseline_value": baseline[p_report],
            "prominence": prom,
            "fwhm_cm1": fwhm,
            "base_low_cm1": base_lo_cm1,
            "base_high_cm1": base_hi_cm1,
            "area_above_chord": area_above_chord,
            "area_above_zero": area_above_zero,
            "second_derivative": d2[p_report],
        }
        if p in plateau_meta:
            peak_entry["from_tied_plateau"] = True
            peak_entry["plateau_span_cm1"] = plateau_meta[p]
        enriched.append(peak_entry)

    # Greedy separation by highest prominence first (standard SciPy priority)
    enriched.sort(key=lambda item: (-item["prominence"], -item["wavenumber_cm1"]))
    selected: List[Dict[str, Any]] = []
    for cand in enriched:
        if any(abs(cand["wavenumber_cm1"] - kept["wavenumber_cm1"]) < min_distance_cm1 for kept in selected):
            continue
        selected.append(cand)
        if len(selected) >= max_peaks:
            break

    # Present in classic FTIR descending wavenumber order (4000 -> 400 cm-1)
    selected.sort(key=lambda item: -item["wavenumber_cm1"])
    for rank, item in enumerate(selected, 1):
        item["peak_number"] = rank
    return selected, tied_spans


# ---------------------------------------------------------------------------
# 5. Band Window Integration Inspector (exact linear endpoint interpolation)
# ---------------------------------------------------------------------------
def _integrate_band_window(
    wn: List[float],
    working_y: List[Optional[float]],
    corrected_y: List[Optional[float]],
    band_window: List[float],
    peaks_up: bool,
    working_y_mode: str,
) -> Dict[str, Any]:
    if (
        not isinstance(band_window, list)
        or len(band_window) != 2
        or any(not _finite(v) for v in band_window)
    ):
        raise ValueError("Enter two finite wavenumbers (cm-1) for the band integration window.")
    lo, hi = float(band_window[0]), float(band_window[1])
    if lo == hi:
        raise ValueError("Band integration start and end wavenumbers must differ.")
    if lo > hi:
        lo, hi = hi, lo

    wn_min, wn_max = min(wn[0], wn[-1]), max(wn[0], wn[-1])
    if lo < wn_min or hi > wn_max:
        raise ValueError(
            "The selected band window (%.2f–%.2f cm-1) must lie within the measured range "
            "(%.2f–%.2f cm-1); extrapolation is not permitted." % (lo, hi, wn_min, wn_max)
        )
    if any(v is None for v in working_y) or any(v is None for v in corrected_y):
        raise ValueError("Band integration requires finite intensity values across the spectrum.")

    # Build ascending view for exact integration without modifying stored order
    rev = wn[0] > wn[-1]
    xs = list(reversed(wn)) if rev else list(wn)
    yw = list(reversed(working_y)) if rev else list(working_y)
    yc = list(reversed(corrected_y)) if rev else list(corrected_y)

    def interp(arr: List[float], target: float) -> float:
        if target == xs[0]:
            return arr[0]
        if target == xs[-1]:
            return arr[-1]
        for k in range(1, len(xs)):
            if xs[k] >= target:
                return arr[k - 1] + (arr[k] - arr[k - 1]) * (target - xs[k - 1]) / (xs[k] - xs[k - 1])
        raise ValueError("Interpolation target out of bounds.")

    sub_x = [lo]
    sub_w = [interp(yw, lo)]
    sub_c = [interp(yc, lo)]
    for xi, wi, ci in zip(xs, yw, yc):
        if lo < xi < hi:
            sub_x.append(xi)
            sub_w.append(wi)
            sub_c.append(ci)
    sub_x.append(hi)
    sub_w.append(interp(yw, hi))
    sub_c.append(interp(yc, hi))

    raw_area = 0.0
    corr_area = 0.0
    chord_area = 0.0
    c_start, c_end = sub_c[0], sub_c[-1]
    span = hi - lo

    for k in range(len(sub_x) - 1):
        dx = sub_x[k + 1] - sub_x[k]
        raw_area += 0.5 * (sub_w[k] + sub_w[k + 1]) * dx
        corr_area += 0.5 * (sub_c[k] + sub_c[k + 1]) * dx
        ch0 = c_start + (c_end - c_start) * (sub_x[k] - lo) / span
        ch1 = c_start + (c_end - c_start) * (sub_x[k + 1] - lo) / span
        if peaks_up:
            chord_area += 0.5 * ((sub_c[k] - ch0) + (sub_c[k + 1] - ch1)) * dx
        else:
            chord_area += 0.5 * ((ch0 - sub_c[k]) + (ch1 - sub_c[k + 1])) * dx

    best_idx = max(range(len(sub_c)), key=lambda idx: sub_c[idx] if peaks_up else -sub_c[idx])
    return {
        "low_cm1": lo,
        "high_cm1": hi,
        "interior_point_count": len(sub_x) - 2,
        "working_trapezoidal_area": raw_area,
        "corrected_trapezoidal_area": corr_area,
        "chord_band_area": chord_area,
        "extremum_wavenumber_cm1": sub_x[best_idx],
        "extremum_value": sub_c[best_idx],
        "working_y_mode": working_y_mode,
        "linearity_note": (
            "Beer-Lambert linear integration applies in absorbance units."
            if working_y_mode == "absorbance"
            else "Calculated in transmittance scale; convert to absorbance for Beer-Lambert linear band area."
        ),
    }


# ---------------------------------------------------------------------------
# 6. Public Entrypoint: analyze(...)
# ---------------------------------------------------------------------------
def analyze(
    series: Dict[str, Any],
    *,
    target_y_mode: str = "source",
    baseline_method: str = "none",
    asls_lambda: float = DEFAULT_ASLS_LAMBDA,
    asls_p: float = 0.01,
    asls_max_iter: int = DEFAULT_ASLS_MAX_ITER,
    window: int = 1,
    poly_order: int = 2,
    peak_min_prominence: Optional[float] = None,
    peak_min_distance_cm1: float = 10.0,
    peak_max_count: int = 25,
    band_window: Optional[List[float]] = None,
    kb_enabled: bool = True,
    kb_profile: str = DEFAULT_KB_PROFILE,
    kb_tolerance_cm1: float = DEFAULT_KB_TOLERANCE_CM1,
    sampling_mode_hint: str = "unspecified",
    detect_d2_shoulders: bool = False,
    resolve_tied_plateaus: bool = False,
) -> Dict[str, Any]:
    """Run full traceable single-spectrum FTIR analysis with optional SCIE Biomass Reading DB."""
    if not isinstance(series, dict):
        raise ValueError("The spectrum payload must be a JSON object.")
    if not isinstance(series.get("conditions", {}), dict):
        raise ValueError("Experimental conditions must be a JSON object.")
    if not isinstance(series.get("notes", []), list):
        raise ValueError("Source notes must be a list.")

    source_units = series.get("source_units")
    if (
        not isinstance(source_units, dict)
        or source_units.get("x") not in VALID_X_UNITS
        or source_units.get("y") not in VALID_Y_MODES
    ):
        raise ValueError(
            "Source units must specify valid x (cm-1 or um) and y (%s)." % ", ".join(VALID_Y_MODES)
        )
    source_x_unit = source_units["x"]
    source_y_mode = source_units["y"]

    if target_y_mode not in VALID_TARGET_Y_MODES:
        raise ValueError("target_y_mode must be source, absorbance, or transmittance_pct.")
    if baseline_method not in VALID_BASELINE_METHODS:
        raise ValueError("baseline_method must be none, linear, rubberband, or asls.")
    if type(window) is not int or window not in VALID_WINDOWS:
        raise ValueError("Smoothing / derivative window must be one of %s." % (VALID_WINDOWS,))
    if type(poly_order) is not int or poly_order not in VALID_POLY_ORDERS:
        raise ValueError("Polynomial order must be 2 (quadratic) or 3 (cubic).")
    if window > 1 and poly_order == 3 and window < 11:
        raise ValueError("Cubic local polynomial (order 3) requires a window of at least 11 points.")

    if not _finite(asls_lambda) or not (1e2 <= float(asls_lambda) <= 1e9):
        raise ValueError("AsLS lambda must be a finite number between 1e2 and 1e9.")
    if not _finite(asls_p) or not (1e-4 <= float(asls_p) <= 0.49):
        raise ValueError("AsLS asymmetry p must be a finite number between 0.0001 and 0.49.")
    if type(asls_max_iter) is not int or not (1 <= asls_max_iter <= 50):
        raise ValueError("AsLS max_iter must be an integer between 1 and 50.")

    if not _finite(peak_min_distance_cm1) or float(peak_min_distance_cm1) < 0:
        raise ValueError("Minimum peak distance must be a nonnegative finite number (cm-1).")
    if type(peak_max_count) is not int or not (1 <= peak_max_count <= 100):
        raise ValueError("Maximum peak count must be an integer between 1 and 100.")

    if type(kb_enabled) is not bool:
        raise ValueError("kb_enabled must be a boolean.")
    if type(detect_d2_shoulders) is not bool:
        raise ValueError("detect_d2_shoulders must be a boolean.")
    if type(resolve_tied_plateaus) is not bool:
        raise ValueError("resolve_tied_plateaus must be a boolean.")
    if kb_profile not in valid_kb_profiles():
        raise ValueError("Invalid kb_profile: %r." % (kb_profile,))
    if not _finite(kb_tolerance_cm1) or not (MIN_KB_TOLERANCE_CM1 <= float(kb_tolerance_cm1) <= MAX_KB_TOLERANCE_CM1):
        raise ValueError(
            "kb_tolerance_cm1 must be a finite number between %.1f and %.1f cm-1."
            % (MIN_KB_TOLERANCE_CM1, MAX_KB_TOLERANCE_CM1)
        )
    if sampling_mode_hint not in VALID_SAMPLING_MODES:
        raise ValueError("sampling_mode_hint must be one of %s." % (VALID_SAMPLING_MODES,))

    points = series.get("points", [])
    if not isinstance(points, list) or not (5 <= len(points) <= 200_000):
        raise ValueError("Analysis requires 5–200,000 valid data points.")
    for row in points:
        if not isinstance(row, list) or len(row) < 2 or not (_finite(row[0]) and _finite(row[1])):
            raise ValueError("Spectral axis and intensity columns must contain finite numbers.")
    if window > 1 and len(points) < window + 4:
        raise ValueError("Not enough points for the selected smoothing/derivative window.")

    analysis_points_sha256 = hashlib.sha256(
        json.dumps(points, separators=(",", ":"), allow_nan=False).encode("utf-8")
    ).hexdigest()

    raw_x = [float(p[0]) for p in points]
    raw_y = [float(p[1]) for p in points]
    n = len(points)

    warnings: List[Dict[str, str]] = []

    # Step 1: X-axis conversion (if wavelength um)
    if source_x_unit == "um":
        if any(v <= 0 for v in raw_x):
            raise ValueError("Wavelength values must be strictly positive (> 0 µm) to convert to cm-1.")
        wn = [10000.0 / v for v in raw_x]
        warnings.append(
            _msg(
                "x_converted_um_to_cm1",
                "Source X axis in µm was explicitly converted to wavenumber using ν̃ = 10000 / λ (µm). Original values are preserved in export.",
                "Kaynak X ekseni (µm) açıkça ν̃ = 10000 / λ (µm) formülüyle dalga sayısına (cm⁻¹) çevrildi. Özgün değerler dışa aktarımda korunur.",
            )
        )
    else:
        wn = list(raw_x)

    strictly_inc = all(b > a for a, b in zip(wn, wn[1:]))
    strictly_dec = all(b < a for a, b in zip(wn, wn[1:]))
    monotonic_x = strictly_inc or strictly_dec
    x_order = (
        "strictly_decreasing"
        if strictly_dec
        else ("strictly_increasing" if strictly_inc else "non_monotonic")
    )

    spacing_stats: Dict[str, Any] = {
        "min_step_cm1": None,
        "max_step_cm1": None,
        "mean_step_cm1": None,
        "cv_percent": None,
    }
    if monotonic_x:
        steps = [abs(b - a) for a, b in zip(wn, wn[1:])]
        mean_step = math.fsum(steps) / len(steps)
        var_step = math.fsum((s - mean_step) ** 2 for s in steps) / len(steps)
        cv_pct = (100.0 * math.sqrt(var_step) / mean_step) if mean_step > 0 else 0.0
        spacing_stats = {
            "min_step_cm1": min(steps),
            "max_step_cm1": max(steps),
            "mean_step_cm1": mean_step,
            "cv_percent": cv_pct,
        }
        if cv_pct > 1.0:
            warnings.append(
                _msg(
                    "nonuniform_wavenumber_grid",
                    "Wavenumber spacing is nonuniform (step range %.4g–%.4g cm-1, CV %.2f%%). Points were not resampled; coordinate-aware QR derivatives use actual coordinates."
                    % (spacing_stats["min_step_cm1"], spacing_stats["max_step_cm1"], cv_pct),
                    "Dalga sayısı aralığı tekdüze değil (adım aralığı %.4g–%.4g cm⁻¹, VK %%%.2f). Yeniden örnekleme yapılmadı; koordinat duyarlı QR türevleri gerçek koordinatları kullanır."
                    % (spacing_stats["min_step_cm1"], spacing_stats["max_step_cm1"], cv_pct),
                )
            )
    else:
        warnings.append(
            _msg(
                "non_monotonic_wavenumber",
                "Wavenumber axis is not strictly monotonic (contains repeated or reversed steps). Points were NOT reordered; baseline correction, derivatives, peak detection, and integration are blocked.",
                "Dalga sayısı ekseni kesin monoton değil (tekrarlı veya ters adımlar var). Noktalar yeniden sıralanmadı; taban çizgisi, türevler, tepe bulma ve integrasyon engellendi.",
            )
        )

    # Check raw Y domain anomalies (informational warnings, NEVER altered)
    if source_y_mode == "transmittance_pct":
        bad_lo = sum(1 for v in raw_y if v <= 0.0)
        bad_hi = sum(1 for v in raw_y if v > 100.0)
        if bad_lo:
            warnings.append(
                _msg(
                    "raw_nonpositive_transmittance",
                    "%d raw points have %%T <= 0. Raw values are retained without clamping." % bad_lo,
                    "%d ham noktada %%T <= 0 değeri var. Ham değerler kırpılmadan korundu." % bad_lo,
                )
            )
        if bad_hi:
            warnings.append(
                _msg(
                    "raw_over_100_transmittance",
                    "%d raw points exceed 100 %%T. Values are retained without scaling or clipping." % bad_hi,
                    "%d ham nokta %%100 T değerini aşıyor. Değerler ölçeklenmeden veya kırpılmadan korundu." % bad_hi,
                )
            )
    elif source_y_mode == "transmittance_frac":
        bad_lo = sum(1 for v in raw_y if v <= 0.0)
        bad_hi = sum(1 for v in raw_y if v > 1.0)
        if bad_lo:
            warnings.append(
                _msg(
                    "raw_nonpositive_transmittance",
                    "%d raw points have fractional T <= 0. Raw values are retained without clamping." % bad_lo,
                    "%d ham noktada kesirli T <= 0 değeri var. Ham değerler kırpılmadan korundu." % bad_lo,
                )
            )
        if bad_hi:
            warnings.append(
                _msg(
                    "raw_over_1_transmittance",
                    "%d raw points exceed fractional T = 1.0. Values are retained without clipping." % bad_hi,
                    "%d ham nokta kesirli T = 1,0 değerini aşıyor. Değerler kırpılmadan korundu." % bad_hi,
                )
            )
    elif source_y_mode == "absorbance":
        neg_a = sum(1 for v in raw_y if v < 0.0)
        if neg_a:
            warnings.append(
                _msg(
                    "raw_negative_absorbance",
                    "%d raw points have negative absorbance (< 0). Values are retained unchanged." % neg_a,
                    "%d ham noktada negatif absorbans (< 0) değeri var. Değerler değiştirilmeden korundu." % neg_a,
                )
            )

    # Step 2: Explicit Y-scale conversion (preserving Kubelka-Munk / Reflectance / log(1/R) provenance)
    if target_y_mode == "source":
        working_y_mode = source_y_mode
    elif source_y_mode in ("kubelka_munk", "log_1_over_r") and target_y_mode == "absorbance":
        # Never falsify Kubelka-Munk or log(1/R) provenance as Beer-Lambert absorbance!
        working_y_mode = source_y_mode
    elif source_y_mode == "reflectance" and target_y_mode == "absorbance":
        working_y_mode = "kubelka_munk"
    else:
        working_y_mode = target_y_mode

    working_y: List[Optional[float]] = []
    conversion_invalid_count = 0
    conversion_clipped_count = 0
    conversion_formula = "none (source scale retained)"

    if working_y_mode == source_y_mode:
        working_y = list(raw_y)
    elif source_y_mode == "reflectance" and working_y_mode == "kubelka_munk":
        refl_scale = 100.0 if (raw_y and max(raw_y) > 1.5) else 1.0
        conversion_formula = "F(R) = (1 - R)^2 / (2 R) (Kubelka-Munk); R <= 0 undefined (null); R > 1 flagged"
        for v in raw_y:
            if v <= 0.0:
                working_y.append(None)
                conversion_invalid_count += 1
            else:
                r_raw = v / refl_scale
                if r_raw > 0.9999:
                    conversion_clipped_count += 1
                    r = 0.9999
                else:
                    r = r_raw
                working_y.append(((1.0 - r) ** 2) / (2.0 * r))
        if conversion_clipped_count:
            warnings.append(
                _msg(
                    "reflectance_over_unity_clamped",
                    "%d reflectance points exceeded 100%% (R > 0.9999) during Kubelka-Munk conversion and were explicitly flagged at R = 0.9999."
                    % conversion_clipped_count,
                    "Kubelka–Munk dönüşümü sırasında %d yansıma noktası %%100 (R > 0,9999) değerini aştı ve R = 0,9999 sınırında açıkça bayraklandı."
                    % conversion_clipped_count,
                )
            )
    elif source_y_mode == "transmittance_pct" and working_y_mode == "absorbance":
        conversion_formula = "A = -log10(%T / 100) for %T > 0; undefined (null) for %T <= 0"
        for v in raw_y:
            if v > 0.0:
                working_y.append(-math.log10(v / 100.0))
            else:
                working_y.append(None)
                conversion_invalid_count += 1
    elif source_y_mode == "transmittance_frac" and working_y_mode == "absorbance":
        conversion_formula = "A = -log10(T) for T > 0; undefined (null) for T <= 0"
        for v in raw_y:
            if v > 0.0:
                working_y.append(-math.log10(v))
            else:
                working_y.append(None)
                conversion_invalid_count += 1
    elif source_y_mode == "absorbance" and working_y_mode == "transmittance_pct":
        conversion_formula = "%T = 100 * 10^(-A)"
        for v in raw_y:
            try:
                tv = 100.0 * (10.0 ** (-v))
                if math.isfinite(tv):
                    working_y.append(tv)
                else:
                    working_y.append(None)
                    conversion_invalid_count += 1
            except OverflowError:
                working_y.append(None)
                conversion_invalid_count += 1
    elif source_y_mode == "transmittance_frac" and working_y_mode == "transmittance_pct":
        conversion_formula = "%T = 100 * T"
        working_y = [100.0 * v for v in raw_y]
    else:
        raise ValueError("Unsupported Y-scale conversion: %s -> %s." % (source_y_mode, working_y_mode))

    if conversion_invalid_count:
        warnings.append(
            _msg(
                "y_conversion_undefined_points",
                "%d points could not be converted (%s) because transmittance <= 0 or overflowed. Undefined points were marked null and never clamped; baseline and derivatives are blocked."
                % (conversion_invalid_count, conversion_formula),
                "%d nokta dönüştürülemedi (%s); geçirgenlik <= 0 veya taşma oluştu. Tanımsız noktalar boş (null) bırakıldı ve kırpılmadı; taban çizgisi ve türevler engellendi."
                % (conversion_invalid_count, conversion_formula),
            )
        )

    peaks_up = working_y_mode in ("absorbance", "kubelka_munk", "log_1_over_r")
    all_working_finite = all(v is not None and math.isfinite(v) for v in working_y)

    if peak_min_prominence is not None:
        if not _finite(peak_min_prominence) or float(peak_min_prominence) < 0:
            raise ValueError("Minimum peak prominence must be a nonnegative finite number.")

    # Step 3: Baseline correction
    baseline: List[Optional[float]] = [None] * n
    corrected_y: List[Optional[float]] = list(working_y)
    baseline_diag: Dict[str, Any] = {"method": baseline_method}

    if baseline_method != "none":
        if not monotonic_x or not all_working_finite:
            warnings.append(
                _msg(
                    "baseline_blocked",
                    "Baseline correction (%s) could not run because the spectrum is non-monotonic or has undefined points."
                    % baseline_method,
                    "Taban çizgisi düzeltmesi (%s) spektrum monoton olmadığı veya tanımsız nokta içerdiği için çalıştırılmadı."
                    % baseline_method,
                )
            )
        else:
            wy_floats = [float(v) for v in working_y]
            upper_hull = not peaks_up
            if baseline_method == "linear":
                base_vals, b_info = _baseline_linear(wn, wy_floats)
            elif baseline_method == "rubberband":
                base_vals, b_info = _baseline_rubberband(wn, wy_floats, upper=upper_hull)
            else:  # asls
                base_vals, b_info = _baseline_asls(
                    wy_floats,
                    lam=float(asls_lambda),
                    p=float(asls_p),
                    max_iter=asls_max_iter,
                    upper=upper_hull,
                    x=wn,
                )
                b_info["metric"] = "sobolev_h2_nonuniform_divided_difference"
                if spacing_stats["cv_percent"] is not None and spacing_stats["cv_percent"] > 1.0:
                    warnings.append(
                        _msg(
                            "asls_nonuniform_grid",
                            "Coordinate-consistent Sobolev-H^2 divided-difference AsLS was applied across nonuniform wavenumber spacing (CV = %.2f%%)."
                            % spacing_stats["cv_percent"],
                            "Tekdüze olmayan dalga sayısı aralığında (VK = %%%.2f) koordinat-tutarlı Sobolev-H² bölünmüş-fark AsLS uygulandı."
                            % spacing_stats["cv_percent"],
                        )
                    )
                if not b_info.get("converged"):
                    warnings.append(
                        _msg(
                            "asls_not_fully_converged",
                            "AsLS reached max_iter (%d) before hitting tolerance (final relative change: %.2e)."
                            % (asls_max_iter, b_info["final_relative_change"] or 0.0),
                            "AsLS yakınsama toleransına ulaşmadan en yüksek yineleme sayısına (%d) ulaştı (son göreli değişim: %.2e)."
                            % (asls_max_iter, b_info["final_relative_change"] or 0.0),
                        )
                    )

            baseline = list(base_vals)
            baseline_diag.update(b_info)

            if working_y_mode in ("absorbance", "kubelka_munk", "log_1_over_r"):
                corrected_y = [yv - bv for yv, bv in zip(wy_floats, base_vals)]
                baseline_diag["correction_formula"] = "Y_corr = Y - baseline (%s)" % working_y_mode
            elif working_y_mode == "transmittance_pct":
                corrected_y = [100.0 + (yv - bv) for yv, bv in zip(wy_floats, base_vals)]
                baseline_diag["correction_formula"] = "%T_corr = 100 + (%T - upper_baseline)"
                warnings.append(
                    _msg(
                        "baseline_in_transmittance_scale",
                        "Baseline correction was applied as an additive offset in %T. Because Beer-Lambert absorption is linear in Absorbance, convert to Absorbance before quantitative area comparisons.",
                        "Taban çizgisi düzeltmesi %T ölçeğinde toplamsal kaydırma olarak uygulandı. Beer-Lambert yasası Absorbans ölçeğinde doğrusal olduğundan nicel alan karşılaştırmaları için önce Absorbans'a çevirmeniz önerilir.",
                    )
                )
            else:
                corrected_y = [1.0 + (yv - bv) for yv, bv in zip(wy_floats, base_vals)]
                baseline_diag["correction_formula"] = "T_corr = 1 + (T - upper_baseline)"
                warnings.append(
                    _msg(
                        "baseline_in_transmittance_scale",
                        "Baseline correction was applied as an additive offset in fractional T. Convert to Absorbance before quantitative area comparisons.",
                        "Taban çizgisi düzeltmesi kesirli T ölçeğinde toplamsal kaydırma olarak uygulandı. Nicel alan karşılaştırmaları için önce Absorbans'a çevirmeniz önerilir.",
                    )
                )

    # Step 4: Smoothing + 1st & 2nd Derivatives
    smoothed_y: List[Optional[float]] = list(corrected_y) if window == 1 else [None] * n
    first_deriv: List[Optional[float]] = [None] * n
    second_deriv: List[Optional[float]] = [None] * n
    y_guards: List[float] = [0.0] * n
    d1_guards: List[float] = [0.0] * n
    d2_guards: List[float] = [0.0] * n
    raw_deriv_unavailable = 0
    filter_diag: Dict[str, Any] = {
        "fit_failure_count": 0,
        "overshoot_count": 0,
        "max_condition_estimate": None,
    }

    all_corrected_finite = all(v is not None and math.isfinite(v) for v in corrected_y)
    if monotonic_x and all_corrected_finite:
        cy_floats = [float(v) for v in corrected_y]
        if window == 1:
            first_deriv, second_deriv, d1_guards, d2_guards, raw_deriv_unavailable = _raw_derivatives_with_guards(
                wn, cy_floats
            )
            if raw_deriv_unavailable:
                warnings.append(
                    _msg(
                        "raw_derivative_unavailable",
                        "%d interior derivative positions had nonfinite gap arithmetic or roundoff guards and were marked unavailable."
                        % raw_deriv_unavailable,
                        "%d iç türev konumunda sonlu olmayan adım aritmetiği veya yuvarlama sınırı nedeniyle türev hesaplanamadı."
                        % raw_deriv_unavailable,
                    )
                )
        else:
            (
                smoothed_y,
                first_deriv,
                second_deriv,
                y_guards,
                d1_guards,
                d2_guards,
                filter_diag,
            ) = local_polynomial_filter(wn, cy_floats, window, poly_order)
            warnings.append(
                _msg(
                    "local_polynomial_active",
                    "Centered local degree-%d polynomial least-squares filter (%d-point window) uses actual wavenumber coordinates via reorthogonalized QR. Filter boundary points are excluded rather than extrapolated."
                    % (poly_order, window),
                    "Merkezli %d. derece yerel polinom en küçük kareler filtresi (%d noktalı pencere) yeniden dikleştirilmiş QR ile gerçek dalga sayısı koordinatlarını kullanır. Pencere uç noktaları ekstrapole edilmeden dışlanır."
                    % (poly_order, window),
                )
            )
            if filter_diag["fit_failure_count"]:
                warnings.append(
                    _msg(
                        "filter_fit_failures",
                        "%d local polynomial windows were ill-conditioned or nonfinite; their values were left null without raw fallback."
                        % filter_diag["fit_failure_count"],
                        "%d yerel polinom penceresi kötü koşullu veya sonlu değildi; ham yedek kullanılmadan boş bırakıldı."
                        % filter_diag["fit_failure_count"],
                    )
                )
            if filter_diag["overshoot_count"]:
                warnings.append(
                    _msg(
                        "filter_overshoots",
                        "%d smoothed values lie outside their local input window range; polynomial fits were not clamped."
                        % filter_diag["overshoot_count"],
                        "%d yumuşatılmış değer yerel girdi aralığının dışına taştı; polinom uyumları kırpılmadı."
                        % filter_diag["overshoot_count"],
                    )
                )

    # Step 5: Peak Detection
    peaks: List[Dict[str, Any]] = []
    tied_spans: List[Dict[str, Any]] = []
    peak_signal = smoothed_y if window > 1 else corrected_y
    y_span, _zero_frac, q_step, sigma_hf = _estimate_signal_scale_and_noise(corrected_y)
    if peak_min_prominence is None:
        default_cap = 0.02 if working_y_mode in ("absorbance", "transmittance_frac") else 2.0
        abs_min = 1e-4 if working_y_mode in ("absorbance", "transmittance_frac") else 1e-2
        if y_span > 0.0:
            smooth_atten = math.sqrt(max(1.0, float(window)))
            noise_floor = max(abs_min, 10.0 * sigma_hf / smooth_atten, 3.5 * q_step)
            eff_min_prom = min(default_cap, max(0.03 * y_span, noise_floor))
        else:
            eff_min_prom = default_cap
    else:
        eff_min_prom = float(peak_min_prominence)

    if monotonic_x and all_corrected_finite:
        peaks, tied_spans = _detect_peaks(
            wn=wn,
            active_y=peak_signal,
            raw_y=raw_y,
            baseline=baseline,
            d2=second_deriv,
            y_guards=y_guards,
            peaks_up=peaks_up,
            min_prominence=eff_min_prom,
            min_distance_cm1=float(peak_min_distance_cm1),
            max_peaks=peak_max_count,
            working_y_mode=working_y_mode,
            resolve_tied_plateaus=resolve_tied_plateaus,
            quantization_step=q_step,
        )
        if tied_spans:
            warnings.append(
                _msg(
                    "tied_peak_plateaus",
                    "%d flat or tied local extrema plateaus were detected and reported as spans rather than forced to a single wavenumber."
                    % len(tied_spans),
                    "%d düz veya eşit yükseklikli yerel tepe platosu tespit edildi; tek bir dalga sayısına zorlanmadan aralık olarak kaydedildi."
                    % len(tied_spans),
                )
            )

    # Step 6: Optional Band Integration Window
    band_result: Optional[Dict[str, Any]] = None
    if band_window is not None:
        if not monotonic_x:
            raise ValueError("Band integration requires a strictly monotonic wavenumber axis.")
        band_result = _integrate_band_window(
            wn, working_y, corrected_y, band_window, peaks_up, working_y_mode
        )

    # Step 7: Verified Active-SCIE Biomass FTIR Reading Database Evaluation
    kb_dict, kb_canon_sha, kb_file_sha = load_kb()
    if kb_enabled:
        biomass_kb_result = evaluate_biomass_kb(
            wn=wn,
            working_y=working_y,
            active_y=peak_signal,
            second_deriv=second_deriv,
            peaks=peaks,
            working_y_mode=working_y_mode,
            monotonic_x=monotonic_x,
            peaks_up=peaks_up,
            window=window,
            peak_min_distance_cm1=float(peak_min_distance_cm1),
            kb_profile=kb_profile,
            kb_tolerance_cm1=float(kb_tolerance_cm1),
            sampling_mode_hint=sampling_mode_hint,
            detect_shoulders=detect_d2_shoulders,
        )
        if biomass_kb_result["d2_raw_noise_caution"]:
            warnings.append(
                _msg(
                    "d2_shoulders_raw_window",
                    "2nd-derivative shoulder detection was enabled on raw points (window=1); raw 3-point d²Y/dν̃² is sensitive to noise. Consider QR window >= 5–11 for shoulder verification.",
                    "2. türev omuz tespiti ham noktalar (pencere=1) üzerinde etkinleştirildi; ham 3 noktalı d²Y/dν̃² gürültüye duyarlıdır. Omuz doğrulaması için QR penceresi >= 5–11 önerilir.",
                )
            )
        if biomass_kb_result["artifact_alerts"]:
            art_codes = ", ".join(a["id"] for a in biomass_kb_result["artifact_alerts"])
            warnings.append(
                _msg(
                    "kb_artifacts_detected",
                    "Biomass Reading DB artifact guards triggered (%d): %s. Inspect the Biomass Reading DB tab before interpreting affected wavenumbers."
                    % (len(biomass_kb_result["artifact_alerts"]), art_codes),
                    "Biyokütle Okuma DB artefakt korumaları tetiklendi (%d): %s. Etkilenen dalga sayılarını yorumlamadan önce Biyokütle Okuma DB sekmesini inceleyin."
                    % (len(biomass_kb_result["artifact_alerts"]), art_codes),
                )
            )
        if biomass_kb_result["indices_blocked_reason"] == "blocked_transmittance_scale":
            warnings.append(
                _msg(
                    "kb_indices_blocked_transmittance",
                    "Semi-quantitative biomass spectral indices (LOI, TCI, HBI, L/C, S/G, Biochar) are null in transmittance scale because Beer–Lambert ratios require Absorbance.",
                    "Yarı-nicel biyokütle spektral indeksleri (LOI, TCI, HBI, L/C, S/G, Biyokömür) geçirgenlik ölçeğinde boş (null) bırakıldı; Beer–Lambert oranları Absorbans ölçeği gerektirir.",
                )
            )
        if biomass_kb_result.get("carbonate_interference") and biomass_kb_result.get("carbonate_guard"):
            cg = biomass_kb_result["carbonate_guard"]
            warnings.append(
                _msg(
                    "kb_loi_carbonate_interference",
                    cg["warning_en"],
                    cg["warning_tr"],
                )
            )
    else:
        biomass_kb_result = {
            "enabled": False,
            "kb_id": kb_dict["meta"]["kb_id"],
            "kb_version": kb_dict["meta"]["kb_version"],
            "kb_sha256": kb_canon_sha,
            "kb_file_sha256": kb_file_sha,
        }

    # Include source notes in warnings cleanly
    for note in series.get("notes", []):
        if isinstance(note, str) and note.strip():
            warnings.append(_msg("source_note", note.strip(), note.strip()))

    # Metrics summary
    wn_min, wn_max = min(wn), max(wn)
    finite_corr = [v for v in corrected_y if v is not None]
    strongest_peak = max(peaks, key=lambda p: p["prominence"]) if peaks else None

    metrics = {
        "wavenumber_min_cm1": wn_min,
        "wavenumber_max_cm1": wn_max,
        "wavenumber_span_cm1": wn_max - wn_min,
        "mean_step_cm1": spacing_stats["mean_step_cm1"],
        "working_y_mode": working_y_mode,
        "y_min": min(finite_corr) if finite_corr else None,
        "y_max": max(finite_corr) if finite_corr else None,
        "peak_count": len(peaks),
        "strongest_peak_cm1": strongest_peak["wavenumber_cm1"] if strongest_peak else None,
        "strongest_peak_intensity": strongest_peak["intensity"] if strongest_peak else None,
        "strongest_peak_prominence": strongest_peak["prominence"] if strongest_peak else None,
        "strongest_peak_fwhm_cm1": strongest_peak["fwhm_cm1"] if strongest_peak else None,
    }

    # Rule-based bilingual findings
    y_label_en = {
        "absorbance": "Absorbance (A)",
        "transmittance_pct": "Transmittance (%T)",
        "transmittance_frac": "Fractional Transmittance (0–1 T)",
        "kubelka_munk": "Kubelka-Munk F(R)",
        "reflectance": "Reflectance (R)",
        "log_1_over_r": "Pseudo-Absorbance log(1/R)",
    }.get(working_y_mode, working_y_mode)
    y_label_tr = {
        "absorbance": "Absorbans (A)",
        "transmittance_pct": "Geçirgenlik (%T)",
        "transmittance_frac": "Kesirli Geçirgenlik (0–1 T)",
        "kubelka_munk": "Kubelka–Munk F(R)",
        "reflectance": "Yansıma (R)",
        "log_1_over_r": "Yalancı Absorbans log(1/R)",
    }.get(working_y_mode, working_y_mode)

    findings: List[Dict[str, str]] = [
        _msg(
            "spectral_range",
            "Recorded spectrum spans %.2f–%.2f cm-1 across %d points (%s; mean step %s cm-1)."
            % (
                wn_min,
                wn_max,
                n,
                x_order.replace("_", " "),
                ("%.4f" % spacing_stats["mean_step_cm1"]) if spacing_stats["mean_step_cm1"] is not None else "n/a",
            ),
            "Kaydedilen spektrum %d noktada %.2f–%.2f cm⁻¹ aralığını kapsar (sıra: %s; ortalama adım %s cm⁻¹)."
            % (
                n,
                wn_min,
                wn_max,
                {"strictly_decreasing": "kesin azalan", "strictly_increasing": "kesin artan", "non_monotonic": "monoton değil"}[x_order],
                ("%.4f" % spacing_stats["mean_step_cm1"]) if spacing_stats["mean_step_cm1"] is not None else "yok",
            ),
        ),
        _msg(
            "working_scale",
            "Active ordinate is %s (source scale: %s; baseline correction: %s; smoothing window: %s)."
            % (
                y_label_en,
                source_y_mode,
                baseline_method,
                "none (raw)" if window == 1 else "%d-point degree-%d QR" % (window, poly_order),
            ),
            "Etkin ordinat ölçeği %s (kaynak ölçeği: %s; taban çizgisi: %s; yumuşatma penceresi: %s)."
            % (
                y_label_tr,
                source_y_mode,
                baseline_method,
                "yok (ham)" if window == 1 else "%d noktalı %d. derece QR" % (window, poly_order),
            ),
        ),
    ]

    if strongest_peak is not None:
        fwhm_en = ("FWHM %.2f cm-1" % strongest_peak["fwhm_cm1"]) if strongest_peak["fwhm_cm1"] is not None else "FWHM not closed within peak bases"
        fwhm_tr = ("FWHM %.2f cm⁻¹" % strongest_peak["fwhm_cm1"]) if strongest_peak["fwhm_cm1"] is not None else "FWHM taban sınırları içinde kapanmadı"
        findings.append(
            _msg(
                "peak_summary",
                "Detected %d %s meeting prominence >= %.4g and separation >= %.2f cm-1. Strongest feature occurs at %.2f cm-1 (prominence %.4g; %s)."
                % (
                    len(peaks),
                    "absorbance peaks" if peaks_up else "transmittance bands",
                    eff_min_prom,
                    float(peak_min_distance_cm1),
                    strongest_peak["wavenumber_cm1"],
                    strongest_peak["prominence"],
                    fwhm_en,
                ),
                "Belirginlik >= %.4g ve minimum aralık >= %.2f cm⁻¹ ölçütünü sağlayan %d %s tespit edildi. En belirgin özellik %.2f cm⁻¹ konumundadır (belirginlik %.4g; %s)."
                % (
                    eff_min_prom,
                    float(peak_min_distance_cm1),
                    len(peaks),
                    "absorbans tepesi" if peaks_up else "geçirgenlik bandı",
                    strongest_peak["wavenumber_cm1"],
                    strongest_peak["prominence"],
                    fwhm_tr,
                ),
            )
        )
    elif monotonic_x and all_corrected_finite:
        findings.append(
            _msg(
                "no_peaks_above_threshold",
                "No interior features exceeded the minimum prominence threshold (%.4g) under the selected settings."
                % eff_min_prom,
                "Seçilen ayarlarla minimum belirginlik eşiğini (%.4g) aşan bir iç tepe/bant bulunmadı."
                % eff_min_prom,
            )
        )

    if kb_enabled:
        kbs = biomass_kb_result["summary"]
        findings.append(
            _msg(
                "biomass_kb_summary",
                "SCIE Biomass Reading DB (%s, ±%.1f cm-1, mode: %s): matched %d/%d peaks to verified active-SCIE literature candidates (%d citations; %d corroborated triads/quartets; %d artifact alerts)."
                % (
                    biomass_kb_result["profile"]["name_en"],
                    float(kb_tolerance_cm1),
                    sampling_mode_hint,
                    kbs["matched_peaks_0th"],
                    kbs["total_peaks_0th"],
                    kbs["matched_source_count"],
                    kbs["corroborated_count"],
                    kbs["artifact_alert_count"],
                ),
                "SCIE Biyokütle Okuma DB (%s, ±%.1f cm⁻¹, kip: %s): %d/%d tepe doğrulanmış aktif-SCIE literatür adaylarıyla eşleştirildi (%d kaynak atfı; %d doğrulanmış üçlü/dörtlü; %d artefakt uyarısı)."
                % (
                    biomass_kb_result["profile"]["name_tr"],
                    float(kb_tolerance_cm1),
                    sampling_mode_hint,
                    kbs["matched_peaks_0th"],
                    kbs["total_peaks_0th"],
                    kbs["matched_source_count"],
                    kbs["corroborated_count"],
                    kbs["artifact_alert_count"],
                ),
            )
        )
        findings.append(
            _msg(
                "scope_boundary",
                "Peak positions, FWHM values, band areas, and SCIE literature candidate matches do NOT constitute automated chemical identification, composition quantification, or independent spectroscopic validation. No LLM inference was used.",
                "Tepe konumları, FWHM değerleri, bant alanları ve SCIE literatür aday eşleşmeleri otomatik kimyasal tanımlama, bileşim nicellemesi veya bağımsız spektroskopik geçerleme DEĞİLDİR. Büyük dil modeli yorumu kullanılmamıştır.",
            )
        )
    else:
        findings.append(
            _msg(
                "scope_boundary",
                "Peak positions, FWHM values, and band areas alone do not identify chemical functional groups, composition, or concentration. Biomass Reading DB matching was disabled; results do not replace independent spectroscopic validation.",
                "Tepe konumları, FWHM değerleri ve bant alanları tek başına kimyasal fonksiyonel grup, bileşim veya derişim kanıtı değildir. Biyokütle Okuma DB eşleştirmesi kapalıdır; sonuçlar bağımsız spektroskopik geçerlemenin yerini tutmaz.",
            )
        )

    deriv_unit = {
        "absorbance": "A / cm-1",
        "transmittance_pct": "%T / cm-1",
        "transmittance_frac": "T / cm-1",
        "kubelka_munk": "F(R) / cm-1",
        "reflectance": "R / cm-1",
        "log_1_over_r": "log(1/R) / cm-1",
    }.get(working_y_mode, "y / cm-1")
    d2_unit = {
        "absorbance": "A / cm-2",
        "transmittance_pct": "%T / cm-2",
        "transmittance_frac": "T / cm-2",
        "kubelka_munk": "F(R) / cm-2",
        "reflectance": "R / cm-2",
        "log_1_over_r": "log(1/R) / cm-2",
    }.get(working_y_mode, "y / cm-2")

    method = {
        "engine_name": ENGINE_NAME,
        "engine_version": VERSION,
        "analysis_points_sha256": analysis_points_sha256,
        "source_x_unit": source_x_unit,
        "source_y_mode": source_y_mode,
        "working_y_mode": working_y_mode,
        "y_conversion_formula": conversion_formula,
        "y_conversion_invalid_count": conversion_invalid_count,
        "x_order": x_order,
        "spacing_cm1": spacing_stats,
        "baseline_method": baseline_method,
        "baseline_diagnostics": baseline_diag,
        "smoothing": (
            "none (raw points)"
            if window == 1
            else "coordinate-aware centered local polynomial least squares; point-count window; scaled reorthogonalized MGS QR"
        ),
        "window": window,
        "poly_order": None if window == 1 else poly_order,
        "derivative_1st": (
            "three-point nonuniform Lagrange dy/d(nu); edges excluded"
            if window == 1
            else "direct 1st derivative of centered local degree-%d QR fit on actual wavenumber coordinates; filter edges excluded"
            % poly_order
        ),
        "derivative_2nd": (
            "three-point nonuniform Lagrange d^2y/d(nu)^2; edges excluded"
            if window == 1
            else "direct 2nd derivative of centered local degree-%d QR fit on actual wavenumber coordinates; filter edges excluded"
            % poly_order
        ),
        "derivative_1st_unit": deriv_unit,
        "derivative_2nd_unit": d2_unit,
        "raw_derivative_numerical_unavailable_count": raw_deriv_unavailable if window == 1 else None,
        "filter_fit_failure_count": filter_diag["fit_failure_count"],
        "filter_overshoot_count": filter_diag["overshoot_count"],
        "filter_max_condition_estimate": filter_diag["max_condition_estimate"],
        "filter_condition_limit": QUADRATIC_CONDITION_LIMIT if window > 1 else None,
        "peak_polarity": "local_maxima_absorbance" if peaks_up else "local_minima_transmittance",
        "peak_min_prominence": eff_min_prom,
        "peak_prominence_auto": peak_min_prominence is None,
        "resolve_tied_plateaus": resolve_tied_plateaus,
        "peak_min_distance_cm1": float(peak_min_distance_cm1),
        "peak_max_count": peak_max_count,
        "peak_rule": (
            "strict interior local extrema exceeding arithmetic roundoff guard; narrow quantized flat plateaus (<=25 cm-1) resolved at midpoint while wide saturation shelves remain tied spans; exact topographic prominence; linear-interpolated FWHM within valley bases without extrapolation; positive-part chord area"
            if resolve_tied_plateaus
            else "strict interior local extrema exceeding arithmetic roundoff guard; exact topographic prominence; linear-interpolated FWHM within valley bases without extrapolation; positive-part chord area; flat plateaus reported as tied spans"
        ),
        "tied_peak_span_count": len(tied_spans),
        "kb_enabled": kb_enabled,
        "kb_id": kb_dict["meta"]["kb_id"],
        "kb_version": kb_dict["meta"]["kb_version"],
        "kb_sha256": kb_canon_sha,
        "kb_profile": kb_profile if kb_enabled else None,
        "kb_tolerance_cm1": float(kb_tolerance_cm1) if kb_enabled else None,
        "sampling_mode_hint": sampling_mode_hint if kb_enabled else None,
        "detect_d2_shoulders": detect_d2_shoulders if kb_enabled else False,
        "chemical_assignment": "literature_candidates_only_not_identification" if kb_enabled else "not_performed",
        "scientific_validation": "not_established",
    }

    return {
        "engine_name": ENGINE_NAME,
        "engine_version": VERSION,
        "series": {k: v for k, v in series.items() if k != "points"},
        "point_count": n,
        "metrics": metrics,
        "peaks": peaks,
        "tied_peak_spans": tied_spans,
        "band_integration": band_result,
        "biomass_kb": biomass_kb_result,
        "warnings": warnings,
        "findings": findings,
        "method": method,
        "data": {
            "wavenumber_cm1": wn,
            "original_x": raw_x,
            "original_y": raw_y,
            "working_y": working_y,
            "baseline": baseline,
            "corrected_y": corrected_y,
            "smoothed_y": smoothed_y,
            "first_derivative": first_deriv,
            "second_derivative": second_deriv,
        },
    }
