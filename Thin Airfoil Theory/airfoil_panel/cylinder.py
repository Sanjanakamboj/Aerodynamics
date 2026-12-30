"""Prescribed circulation on a periodic unit-diameter cylinder."""

import numpy as np
from scipy import linalg

from .panel import _PanelGeometry


def verify_cylinder(n: int = 161, alpha_deg: float = 7.0, gamma_circ: float = 0.0):
    """Return summary and midpoint comparisons against exact cylinder flow.

    The unit stream is inclined by alpha_deg. Positive circulation is
    counterclockwise and therefore produces negative lift. The analytical
    speed is evaluated at the same polar angle on the true radius 0.5.
    """
    if not isinstance(n, (int, np.integer)) or n < 4:
        raise ValueError("A cylinder needs an integer panel count of at least four.")
    alpha_deg, gamma_circ = float(alpha_deg), float(gamma_circ)
    if not np.isfinite([alpha_deg, gamma_circ]).all():
        raise ValueError("Incidence and prescribed circulation must be finite.")
    theta = np.linspace(0, 2 * np.pi, n + 1)
    x, y = 0.5 + 0.5 * np.cos(theta), 0.5 * np.sin(theta)
    x[-1], y[-1] = x[0], y[0]
    panels = _PanelGeometry(x, y)
    normal, tangent = panels._panel_influences()

    # Identify the two copies of the seam node before prescribing circulation.
    for influence in (normal, tangent):
        influence[:, 0] += influence[:, -1]
    system = normal[:, :-1]
    system[-1] = 0.5 * (panels.L + np.roll(panels.L, 1))
    alpha = np.deg2rad(alpha_deg)
    ca, sa = np.cos(alpha), np.sin(alpha)
    vn0 = ca * panels.nx + sa * panels.ny
    vt0 = ca * panels.c + sa * panels.s
    strengths, _, rank, singular = linalg.lstsq(system, np.r_[-vn0, gamma_circ])
    if rank != n:
        raise ValueError("Rank-deficient periodic cylinder system.")
    vn = system[:-1] @ strengths + vn0
    vt = tangent[:, :-1] @ strengths + vt0
    cp = 1 - vt**2
    theta_mid = (theta[:-1] + theta[1:]) / 2
    vt_exact = -2 * np.sin(theta_mid - alpha) + gamma_circ / np.pi
    cp_exact = 1 - vt_exact**2
    cp_err = cp - cp_exact
    circulation = float(system[-1] @ strengths)
    # Resolved unit pressure forces projected onto lift and drag directions.
    cl_cp = float((cp * panels.L) @ vt0)
    cd_cp = float(-(cp * panels.L) @ vn0)
    summary = {
        "case": "cylinder",
        "n": int(n),
        "alpha_deg": alpha_deg,
        "gamma": gamma_circ,
        "circulation": circulation,
        "cl_exact": -2 * gamma_circ,
        "cl_circ": -2 * circulation,
        "cl_cp": cl_cp,
        "cd_cp": cd_cp,
        "err_cl_circ": 2 * abs(circulation - gamma_circ),
        "err_cl_cp": abs(cl_cp + 2 * gamma_circ),
        "err_cd": abs(cd_cp),
        "cp_l1": float(np.average(abs(cp_err), weights=panels.L)),
        "cp_rms": float(np.sqrt(np.average(cp_err**2, weights=panels.L))),
        "cp_max": float(np.max(abs(cp_err))),
        "normal_residual": float(np.max(abs(vn))),
        "rank": int(rank),
        "cond": float(singular[0] / singular[-1]),
    }
    profile = [
        {
            "n": int(n),
            "alpha_deg": alpha_deg,
            "gamma": gamma_circ,
            "theta_deg": float(np.rad2deg(theta_mid[i])),
            "x": float(panels.xm[i]),
            "y": float(panels.ym[i]),
            "vt_num": float(vt[i]),
            "vt_exact": float(vt_exact[i]),
            "cp_num": float(cp[i]),
            "cp_exact": float(cp_exact[i]),
            "cp_error": float(cp_err[i]),
        }
        for i in range(n)
    ]
    return summary, profile
