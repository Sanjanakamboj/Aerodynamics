"""Degree-five class–shape transformation for round-nosed airfoil sections."""

from dataclasses import dataclass
from math import comb

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from .airfoil import Airfoil
from .spacing import cosine_spacing

DEGREE = 5
_CHECK_X = cosine_spacing(2049)


def _basis(x):
    """Bernstein polynomials multiplied by the class function sqrt(x) (1-x)."""
    b = [comb(DEGREE, i) * x**i * (1 - x) ** (DEGREE - i) for i in range(DEGREE + 1)]
    return np.stack(b, axis=-1) * np.expand_dims(np.sqrt(x) * (1 - x), -1)


def _nose_camber(x):
    # Same on both surfaces, so it changes the mean-line slope but not nose radius.
    return x * (1 - x) ** (DEGREE + 0.5)


def eval_cst(x, au, al, te_mid, te_gap, le_weight=0.0):
    b = _basis(x)
    mean = x * te_mid + le_weight * _nose_camber(x)
    return b @ au + mean + x * te_gap / 2, b @ al + mean - x * te_gap / 2


@dataclass(frozen=True)
class CSTSeed:
    au: np.ndarray
    al: np.ndarray
    te_mid: float
    te_gap: float
    ref_t: float
    rms_error: float
    max_error: float
    le_weight: float = 0.0


@dataclass(frozen=True)
class CSTDesign:
    name: str
    au: np.ndarray
    al: np.ndarray
    te_mid: float
    te_gap: float
    n_pts: int = 200
    le_weight: float = 0.0

    def geometry(self):
        x = cosine_spacing(self.n_pts)
        meta = {
            "au": np.asarray(self.au).tolist(),
            "al": np.asarray(self.al).tolist(),
            "te_mid": float(self.te_mid),
            "te_gap": float(self.te_gap),
            "le_weight": float(self.le_weight),
        }
        yu, yl = eval_cst(x, **meta)
        meta["n_pts"] = int(self.n_pts)
        return Airfoil(self.name, "cst", x, yu, x.copy(), yl, meta=meta)


def _normalized_surfaces(ref):
    """Rotate the ordered contour about its geometric nose into a unit chord."""
    upper = np.column_stack((ref.xu, ref.yu))
    lower = np.column_stack((ref.xl, ref.yl))
    pts = np.vstack((upper[::-1], lower))
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    arc, keep = np.unique(arc, return_index=True)
    pts = pts[keep]
    te = (pts[0] + pts[-1]) / 2
    curve = CubicSpline(arc, pts)
    i = np.argmax(np.linalg.norm(pts - te, axis=1))
    if i == 0 or i == len(pts) - 1:
        raise ValueError("Cannot locate the nose between trailing-edge endpoints")
    nose = minimize_scalar(
        lambda s: -np.sum((curve(s) - te) ** 2),
        method="bounded",
        bounds=(arc[i - 1], arc[i + 1]),
        options={"xatol": 1e-13},
    ).x
    le = curve(nose)
    dx, dy = te - le
    pts = (pts - le) @ np.array([[dx, -dy], [dy, dx]]) / (dx**2 + dy**2)
    # An oblique trailing edge leaves the two endpoints at slightly different x.
    # Scale x on each branch to end at one, preserving the projected vertical gap.
    up, lo = pts[arc < nose][::-1], pts[arc > nose]
    for surface in (up, lo):
        surface[:, 0] /= surface[-1, 0]
        if np.any(np.diff(surface[:, 0]) <= 0) or surface[0, 0] < -1e-12:
            raise ValueError("CST needs single-valued upper and lower surfaces")
        surface[0, 0] = max(surface[0, 0], 0.0)
    return up, lo


def _peak(f):
    """Locate the largest sampled peak, then refine it independently of export spacing."""
    values = f(_CHECK_X)
    i = int(np.argmax(values))
    if i in (0, len(values) - 1):
        return float(_CHECK_X[i]), float(values[i])
    opt = minimize_scalar(
        lambda x: -f(x),
        bounds=(_CHECK_X[i - 1], _CHECK_X[i + 1]),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return float(opt.x), float(-opt.fun)


def fit_cst_seed(ref: Airfoil) -> CSTSeed:
    """Fit both surfaces together. Errors are ordinate residuals in chord units."""
    up, lo = _normalized_surfaces(ref)
    mid = float((up[-1, 1] + lo[-1, 1]) / 2)
    gap = float(up[-1, 1] - lo[-1, 1])
    x, y = np.vstack((up, lo)).T
    sign = np.r_[np.ones(len(up)), -np.ones(len(lo))]
    b = _basis(x)
    # The two first coefficients have opposite signs and identical magnitude.
    matrix = np.column_stack(
        (
            sign * b[:, 0],
            b[:, 1:] * (sign > 0)[:, None],
            b[:, 1:] * (sign < 0)[:, None],
            _nose_camber(x),
        )
    )
    target = y - x * (mid + sign * gap / 2)
    w, _, rank, _ = np.linalg.lstsq(matrix, target, rcond=None)
    if rank != matrix.shape[1] or w[0] <= 0 or gap <= 0:
        raise ValueError("Need a resolved rounded nose and positive trailing-edge gap")
    au, al = w[: DEGREE + 1], np.r_[-w[0], w[DEGREE + 1 : -1]]
    error = matrix @ w - target
    _, ref_t = _peak(lambda x: _basis(x) @ (au - al) + x * gap)
    return CSTSeed(
        au,
        al,
        mid,
        gap,
        ref_t,
        float(np.sqrt(np.mean(error**2))),
        float(np.max(abs(error))),
        float(w[-1]),
    )


def cst_param_bounds(t_min=0.12, t_max=0.14):
    """Peak thickness followed by five half-thickness and five mean-line offsets."""
    return [(t_min, t_max)] + [(-0.05, 0.05)] * DEGREE + [(-0.04, 0.04)] * DEGREE


def build_cst_design(seed, params, name="CST", n_pts=200):
    p = np.asarray(params, dtype=float)
    if p.shape != (2 * DEGREE + 1,) or not np.isfinite(p).all() or p[0] <= seed.te_gap:
        raise ValueError(
            "Expected peak thickness above the trailing-edge gap and ten offsets"
        )
    half = (seed.au - seed.al) / 2
    mean = (seed.au + seed.al) / 2
    half[1:] += p[1 : DEGREE + 1]
    mean[1:] += p[DEGREE + 1 :]
    # Largest scale that keeps 2*scale*half(x) + x*gap <= requested thickness.
    _, ratio = _peak(lambda x: 2 * (_basis(x) @ half) / (p[0] - x * seed.te_gap))
    half /= ratio
    return CSTDesign(
        name, mean + half, mean - half, seed.te_mid, seed.te_gap, n_pts, seed.le_weight
    )


def check_cst_constraints(design, t_min=0.12, t_max=0.14):
    au, al = np.asarray(design.au), np.asarray(design.al)
    if not np.isfinite(
        np.r_[au, al, design.te_gap, design.te_mid, design.le_weight]
    ).all():
        return False, "nonfinite", {}
    if au[0] <= 0 or abs(au[0] + al[0]) > 1e-12:
        return False, "nose_coeff", {}
    if design.te_gap <= 0:
        return False, "te_gap", {}

    def thickness(x):
        return _basis(x) @ (au - al) + x * design.te_gap

    def camber(x):
        return _basis(x) @ ((au + al) / 2) + design.le_weight * _nose_camber(x)

    xt, t = _peak(thickness)
    xc, c = _peak(camber)
    metrics = {
        "t_max": t,
        "x_t": xt,
        "c_max": c,
        "x_c": xc,
        "te_gap": float(design.te_gap),
    }
    th, yc = thickness(_CHECK_X), camber(_CHECK_X)
    if np.any(th[1:] <= 0):
        return False, "crossing", metrics
    if not t_min - 1e-12 <= t <= t_max + 1e-12:
        return False, "thickness_bounds", metrics
    if c > 0.06 or yc.min() < -1e-12:
        return False, "camber_bounds", metrics
    if c > 1e-12 and not 0.2 <= xc <= 0.6:
        return False, "camber_pos", metrics
    for values, label in ((th, "thickness"), (yc, "camber")):
        i = np.argmax(values)
        if np.any(np.diff(values[: i + 1]) < -1e-12) or np.any(
            np.diff(values[i:]) > 1e-12
        ):
            return False, "multi_peak_" + label, metrics
        # Screen for repeated curvature reversals even in a single-peaked profile.
        turns = np.diff(np.diff(values) / np.diff(_CHECK_X))
        turns = turns[np.abs(turns) > 1e-10]
        if np.count_nonzero(np.diff(np.sign(turns))) > 2:
            return False, "ripple_" + label, metrics
    return True, "ok", metrics
