"""Compare thin airfoil theory with refined NACA panel calculations."""

import math
from dataclasses import dataclass

import numpy as np

from .geometry import naca4_coords
from .panel import LinearVortexPanelSolver
from .thin_airfoil import thin_airfoil_naca4

ANGLES = tuple(range(-8, 16))
COUNTS = (40, 80, 160, 320, 640, 1280)
TOL_CL, TOL_CM = 0.05, 0.01
MIN_NORMAL = 0.10
MIN_DERIV = 1e-6
MAX_IMBALANCE = 0.01


def section_grid():
    """Generate 43 distinct mean lines, each at 12 nominal thicknesses."""
    for m in range(7):
        for p in range(2, 9) if m else (0,):
            for t in range(2, 25, 2):
                yield m / 100, p / 10, t / 100


def classify_joint(
    err_cl, step_cl, err_cm, step_cm, tol_cl=TOL_CL, tol_cm=TOL_CM, *, imbalance=0.0
):
    """Apply a one-step sensitivity band to absolute load discrepancies.

    The last change on refinement is a diagnostic, not a bound on true error.
    A pressure-force imbalance can veto a classification even for stable loads.
    """
    if not all(math.isfinite(v) and v > 0 for v in (tol_cl, tol_cm)):
        raise ValueError("Use finite positive tolerances.")
    values = (err_cl, step_cl, err_cm, step_cm, imbalance)
    if not all(math.isfinite(v) and v >= 0 for v in values):
        return "unresolved"
    if step_cl > tol_cl / 5 or step_cm > tol_cm / 5 or imbalance > MAX_IMBALANCE:
        return "unresolved"
    if err_cl - step_cl > tol_cl or err_cm - step_cm > tol_cm:
        return "outside"
    if err_cl + step_cl <= tol_cl and err_cm + step_cm <= tol_cm:
        return "within"
    return "borderline"


def _quad_deriv(q0, q45, q90, a_rad):
    """Exact per-radian derivative of a constant plus second harmonics."""
    return (q90 - q0) * np.sin(2 * a_rad) + (2 * q45 - q0 - q90) * np.cos(2 * a_rad)


def _normal(r):
    a = math.radians(r.alpha_deg)
    return r.cl_cp * math.cos(a) + r.cd_cp * math.sin(a)


def _distance(a, b):
    return abs(a - b) if a is not None and b is not None else None


@dataclass(frozen=True)
class Mesh:
    section: tuple[float, float, float]
    edge: str
    n: int
    alpha_l0_deg: float
    slope_per_rad: float
    angles: dict


def evaluate_mesh(m, p, t, n, alphas=ANGLES, *, edge="sharp"):
    """Solve one mesh, using pressure forces for both chordwise positions."""
    if not isinstance(n, (int, np.integer)) or n < 4 or n % 2:
        raise ValueError("Use an even total count of at least four panels.")
    if edge not in ("sharp", "finite"):
        raise ValueError("Use sharp or finite trailing edges.")
    alphas = tuple(alphas)
    if not alphas or len(set(alphas)) != len(alphas) or not np.isfinite(alphas).all():
        raise ValueError("Supply distinct finite incidences in degrees.")
    xy = naca4_coords(m, p, t, n // 2, sharp_te=edge == "sharp")
    solver = LinearVortexPanelSolver(*xy)
    # Unit-stream basis probes. Only requested angles appear in the sweep.
    r0, r45, r90 = solver.solve_many((0, 45, 90))
    a, b = r0.cl_circ, r90.cl_circ
    rad = np.deg2rad(alphas)
    dq = _quad_deriv(r0.cm_c4, r45.cm_c4, r90.cm_c4, rad)
    dcn = _quad_deriv(_normal(r0), _normal(r45), _normal(r90), rad)
    points = {}
    for alpha, dm, dn in zip(alphas, dq, dcn, strict=True):
        r = r0 if alpha == 0 else solver.solve(alpha)
        cn = _normal(r)
        if not np.isfinite(
            [cn, dm, dn, r.cl_circ, r.cm_c4, r.source_flux, r.no_penetration_residual]
        ).all():
            raise ArithmeticError("Non-finite panel result.")
        points[alpha] = {
            "cl_circ": r.cl_circ,
            "cl_cp": r.cl_cp,
            "cd_cp": r.cd_cp,
            "cm_c4": r.cm_c4,
            "cn": cn,
            "x_cp": 0.25 - r.cm_c4 / cn if abs(cn) >= MIN_NORMAL else None,
            "x_ac": 0.25 - float(dm / dn) if abs(dn) >= MIN_DERIV else None,
            "source_flux": r.source_flux,
            "normal_residual": r.no_penetration_residual,
        }
    return Mesh(
        (m, p, t), edge, n, math.degrees(math.atan2(-a, b)), math.hypot(a, b), points
    )


def _check_pair(fine, prev):
    if (
        fine.section != prev.section
        or fine.edge != prev.edge
        or fine.angles.keys() != prev.angles.keys()
        or fine.n <= prev.n
    ):
        raise ValueError(
            "Compare increasing meshes of the same section, edge and angles."
        )


def compare_fine_prev(fine, prev):
    """Return per-angle differences. Suppress both CP positions for a weak load."""
    _check_pair(fine, prev)
    m, p, _ = fine.section
    rows = []
    for alpha, f in fine.angles.items():
        pr = prev.angles[alpha]
        tat = thin_airfoil_naca4(m, p, alpha)
        err_cl, step_cl = abs(f["cl_circ"] - tat.cl), abs(f["cl_circ"] - pr["cl_circ"])
        err_cm, step_cm = abs(f["cm_c4"] - tat.cm_c4), abs(f["cm_c4"] - pr["cm_c4"])
        imbalance = max(abs(f["cl_cp"] - f["cl_circ"]), abs(f["cd_cp"]))
        cp_ok = abs(tat.cl) >= MIN_NORMAL and f["x_cp"] is not None
        cp = f["x_cp"] if cp_ok else None
        cp_tat = tat.x_cp if cp_ok else None
        rows.append(
            {
                "alpha_deg": alpha,
                "cl_tat": tat.cl,
                "cl_circ": f["cl_circ"],
                "err_cl": err_cl,
                "step_cl": step_cl,
                "cm_tat": tat.cm_c4,
                "cm_c4": f["cm_c4"],
                "err_cm": err_cm,
                "step_cm": step_cm,
                "cl_cp": f["cl_cp"],
                "cd_cp": f["cd_cp"],
                "imbalance": imbalance,
                "cn": f["cn"],
                "x_cp_tat": cp_tat,
                "x_cp": cp,
                "err_x_cp": _distance(cp, cp_tat),
                "step_x_cp": _distance(cp, pr["x_cp"]),
                "x_ac": f["x_ac"],
                "err_x_ac": _distance(f["x_ac"], 0.25),
                "step_x_ac": _distance(f["x_ac"], pr["x_ac"]),
                "status": classify_joint(
                    err_cl, step_cl, err_cm, step_cm, imbalance=imbalance
                ),
            }
        )
    return rows


def mesh_audit_row(curr, prev=None):
    """Keep section metrics once per mesh, taking maxima over the requested angles."""
    if prev is not None:
        _check_pair(curr, prev)

    def max_step(key):
        if prev is None:
            return None
        steps = (
            _distance(v[key], prev.angles[angle][key])
            for angle, v in curr.angles.items()
        )
        return max((s for s in steps if s is not None), default=None)

    points = curr.angles.values()
    tat = thin_airfoil_naca4(*curr.section[:2], 0)
    a0 = curr.alpha_l0_deg
    return {
        "n": curr.n,
        "alpha_l0_deg": a0,
        "alpha_l0_tat_deg": tat.alpha_l0_deg,
        "err_alpha_l0_deg": abs(a0 - tat.alpha_l0_deg),
        # A symmetric section can place the root just below 0° by roundoff.
        "root_in_range": min(curr.angles) - 1e-10 <= a0 <= max(curr.angles) + 1e-10,
        "slope_per_rad": curr.slope_per_rad,
        "slope_tat_per_rad": 2 * math.pi,
        "err_slope_per_rad": abs(curr.slope_per_rad - 2 * math.pi),
        "step_alpha_l0_deg": None if prev is None else abs(a0 - prev.alpha_l0_deg),
        "step_slope_per_rad": None
        if prev is None
        else abs(curr.slope_per_rad - prev.slope_per_rad),
        "max_step_cl": max_step("cl_circ"),
        "max_step_cm": max_step("cm_c4"),
        "max_step_x_cp": max_step("x_cp"),
        "max_step_x_ac": max_step("x_ac"),
        "max_lift_mismatch": max(abs(v["cl_circ"] - v["cl_cp"]) for v in points),
        "max_abs_cd": max(abs(v["cd_cp"]) for v in points),
        "max_abs_source_flux": max(abs(v["source_flux"]) for v in points),
        "max_normal_residual": max(v["normal_residual"] for v in points),
    }
