"""Flat-plate circulation limit and finite-thickness section refinement checks."""

import numpy as np

from .geometry import naca4_coords
from .panel import LinearVortexPanelSolver, PanelResult
from .thin_airfoil import thin_airfoil_naca4


def _loads(r: PanelResult) -> dict:
    return {
        "cl_circ": r.cl_circ,
        "cl_cp": r.cl_cp,
        "cd_cp": r.cd_cp,
        "cm_c4": r.cm_c4,
        "lift_mismatch": abs(r.cl_circ - r.cl_cp),
        "normal_residual": r.no_penetration_residual,
        "kutta_residual": abs(float(r.gamma[0] + r.gamma[-1])),
        "source_flux": r.source_flux,
        "gap": r.te_gap,
    }


def flat_plate_study(alpha_deg: float = 5.0) -> list[dict]:
    """Approach the inviscid plate with successively thinner sharp sections.

    At zero thickness the faces coincide. Compare circulation with 2π sin α,
    retaining pressure diagnostics to show the loss of nose resolution.
    """
    tat = thin_airfoil_naca4(0, 0, alpha_deg)
    cl_exact = float(2 * np.pi * np.sin(np.deg2rad(alpha_deg)))
    rows = []
    for n in (320, 640):
        for t in (0.03, 0.01, 0.003, 0.001):
            coords = naca4_coords(0, 0, t, n // 2, sharp_te=True)
            r = LinearVortexPanelSolver(*coords).solve(alpha_deg)
            rows.append(
                {
                    "section": "flat-plate limit",
                    "edge": "sharp",
                    "n": n,
                    "t_c": t,
                    "alpha_deg": r.alpha_deg,
                    **_loads(r),
                    "cl_tat": tat.cl,
                    "cm_tat": tat.cm_c4,
                    "cl_exact": cl_exact,
                    "err_cl_circ": abs(r.cl_circ - cl_exact),
                    "err_cl_cp": abs(r.cl_cp - cl_exact),
                    "cp_min": float(r.cp.min()),
                }
            )
    return rows


def _aft_pressure(x: np.ndarray, cp: np.ndarray) -> float:
    # Use only the aft surface. Near the nose, offsets normal to a cambered
    # mean line can reverse the order of the first few chord stations.
    aft = x > 0.9
    return float(np.interp(0.98, x[aft], cp[aft]))


def naca_study(alpha_deg: float = 5.0) -> tuple[list[dict], list[dict]]:
    """Return section summaries and every midpoint in counterclockwise order.

    The mean-line predictions provide comparisons, not exact lift or moment
    targets for these 12% thick sections. Both edge treatments retain their
    own geometry at all resolutions.
    """
    rows, profiles = [], []
    for section, m, p in (("NACA0012", 0.0, 0.0), ("NACA2412", 0.02, 0.4)):
        tat = thin_airfoil_naca4(m, p, alpha_deg)
        for edge in ("finite", "sharp"):
            for n in (80, 160, 320, 640, 1280):
                half = n // 2
                coords = naca4_coords(m, p, 0.12, half, sharp_te=edge == "sharp")
                solver = LinearVortexPanelSolver(*coords)
                r, x_flow, y_flow = solver.solve_many((alpha_deg, 0.0, 90.0))
                # Linear superposition gives CL = A cos α + B sin α.
                # The two basis flows are algebraic probes of this system.
                a, b = x_flow.cl_circ, y_flow.cl_circ
                case = {
                    "section": section,
                    "edge": edge,
                    "n": n,
                    "alpha_deg": r.alpha_deg,
                }
                rows.append(
                    {
                        **case,
                        "t_c": 0.12,
                        **_loads(r),
                        "alpha_l0_deg": float(np.rad2deg(np.arctan2(-a, b))),
                        "slope_at_l0_per_rad": float(np.hypot(a, b)),
                        "cl_tat": tat.cl,
                        "cm_tat": tat.cm_c4,
                        "alpha_l0_tat_deg": tat.alpha_l0_deg,
                        "slope_tat_per_rad": 2 * np.pi,
                        "upper_cp_98": _aft_pressure(
                            r.xm[half - 1 :: -1], r.cp[half - 1 :: -1]
                        ),
                        "lower_cp_98": _aft_pressure(r.xm[half:], r.cp[half:]),
                    }
                )
                profiles.extend(
                    {
                        **case,
                        "panel": j,
                        "side": "upper" if j < half else "lower",
                        "x": float(r.xm[j]),
                        "y": float(r.ym[j]),
                        "cp": float(r.cp[j]),
                        "vt": float(r.vt[j]),
                        "length": float(solver.L[j]),
                    }
                    for j in range(n)
                )
    return rows, profiles
