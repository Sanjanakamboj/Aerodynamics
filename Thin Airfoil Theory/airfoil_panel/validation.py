"""Paired wind-tunnel comparisons for the two benchmark sections."""

from collections import defaultdict
from functools import lru_cache

import numpy as np

from .geometry import naca4_coords
from .panel import LinearVortexPanelSolver
from .thin_airfoil import thin_airfoil_naca4

SECTIONS = {"NACA0012": (0.0, 0.0, 0.12), "NACA2412": (0.02, 0.4, 0.12)}
CONFIGS = {"panel": (1280, False), "coarse": (640, False), "sharp": (1280, True)}
LOW_ALPHA_MAX = 6.5


def _paired(*columns):
    data = np.asarray(columns, dtype=float)
    if data.ndim != 2:
        raise ValueError("Supply equal length one-dimensional columns.")
    return data[:, np.all(np.isfinite(data), axis=0)]


def residual_stats(station, prediction, measurement):
    """Count paired values only. The station is either angle (deg) or x/c."""
    x, pred, obs = _paired(station, prediction, measurement)
    err = pred - obs
    worst = np.argmax(abs(err)) if x.size else None
    return {
        "n_total": len(station),
        "n": len(x),
        "bias": float(np.mean(err)) if x.size else None,
        "rmse": float(np.sqrt(np.mean(err**2))) if x.size else None,
        "max_abs": float(abs(err[worst])) if x.size else None,
        "worst_at": float(x[worst]) if x.size else None,
    }


def fit_lift_linear(angles, cl):
    """Least squares on the supplied angles. Suppress extrapolated roots."""
    x, y = _paired(angles, cl)
    if np.unique(x).size < 3:
        return None, None
    slope, intercept = np.polyfit(np.deg2rad(x), y, 1)
    if abs(slope) < 1e-12:
        return float(slope), None
    root = float(np.rad2deg(-intercept / slope))
    return float(slope), root if x.min() - 1e-10 <= root <= x.max() + 1e-10 else None


def interp_panel_cp(xm, cp, side, x_query):
    """Match the physical chord position on one surface, without extrapolation."""
    xm, cp = np.asarray(xm), np.asarray(cp)
    if xm.ndim != 1 or len(xm) < 4 or len(xm) % 2 or cp.shape != xm.shape:
        raise ValueError(
            "Expected two equal faces of midpoint coordinates and pressures."
        )
    if side not in ("upper", "lower"):
        raise ValueError("Expected upper or lower.")
    half = len(xm) // 2
    face = slice(half - 1, None, -1) if side == "upper" else slice(half, None)
    x, y = xm[face], cp[face]
    # Thickness normal to the mean line can cause a reversal near the nose.
    start = np.argmin(x)
    x, y = x[start:], y[start:]
    if len(x) < 2 or np.any(np.diff(x) <= 0) or not np.isfinite([x, y]).all():
        raise ValueError("Surface does not have an ordered chordwise branch.")
    return np.interp(x_query, x, y, left=np.nan, right=np.nan)


@lru_cache(maxsize=6)
def _solver(section, config):
    n, sharp = CONFIGS[config]
    return LinearVortexPanelSolver(
        *naca4_coords(*SECTIONS[section], n // 2, sharp_te=sharp)
    )


def evaluate_forces(rows):
    """Keep force measurements and model predictions on their original angle grid."""
    result = []
    for r in rows:
        sec, a = r["section"], r["alpha_deg"]
        m, p, _ = SECTIONS[sec]
        tat = thin_airfoil_naca4(m, p, a)
        row = {**r, "cl_tat": tat.cl, "cm_tat": tat.cm_c4}
        for name in CONFIGS:
            sol = _solver(sec, name).solve(a)
            row["cl_" + name] = sol.cl_circ
            row["cm_" + name] = sol.cm_c4
            if name == "panel":
                row["cl_pressure"] = sol.cl_cp
                row["cd_residual"] = sol.cd_cp
        for key in ("cl", "cm"):
            row["delta_" + key] = row[key + "_panel"] - row[key + "_exp"]
            row["step_" + key] = abs(row[key + "_panel"] - row[key + "_coarse"])
        row["low_angle"] = abs(a) <= LOW_ALPHA_MAX
        result.append(row)
    return result


def group_rows(rows, *keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[key] for key in keys)].append(r)
    return groups


def force_metrics(forces):
    """Use identical angles for each experimental/model pair and never pool runs."""
    errors, fits = [], []
    for (series, sec), rows in group_rows(forces, "series", "section").items():
        models = ["tat", *CONFIGS]
        if "cl_xfoil" in rows[0]:
            models.append("xfoil")
            if any(r["viscous_status"] != "not_requested" for r in rows):
                models.append("viscous")
        for model in models:
            key = {"series": series, "section": sec, "model": model}
            for domain in ("full", "low", "high"):
                selected = [
                    r
                    for r in rows
                    if domain == "full" or r["low_angle"] == (domain == "low")
                ]
                a = [r["alpha_deg"] for r in selected]
                for q in ("cl", "cm"):
                    pred = [r[q + "_" + model] for r in selected]
                    obs = [r[q + "_exp"] for r in selected]
                    stat = residual_stats(a, pred, obs)
                    errors.append({**key, "domain": domain, "quantity": q, **stat})
                    if q == "cl" and domain == "low":
                        x, measured, predicted = _paired(a, obs, pred)
                        sm, am = fit_lift_linear(x, measured)
                        sp, ap = fit_lift_linear(x, predicted)
                        fits.append(
                            {
                                **key,
                                "n": len(x),
                                "slope_exp_per_rad": sm,
                                "slope_model_per_rad": sp,
                                "delta_slope_per_rad": None
                                if sm is None or sp is None
                                else sp - sm,
                                "alpha_l0_exp_deg": am,
                                "alpha_l0_model_deg": ap,
                                "delta_alpha_l0_deg": None
                                if am is None or ap is None
                                else ap - am,
                            }
                        )
    return errors, fits


def evaluate_pressure(rows):
    """Interpolate the numerical values only. Keep unpaired observations explicit."""
    matched, scores = [], []
    for (series, sec, a, side), group in group_rows(
        rows, "series", "section", "alpha_deg", "side"
    ).items():
        x = np.array([r["x"] for r in group])
        cp = [r["cp_exp"] for r in group]
        values = {}
        for config in CONFIGS:
            sol = _solver(sec, config).solve(a)
            values[config] = interp_panel_cp(sol.xm, sol.cp, side, x)
            scores.append(
                {
                    "series": series,
                    "section": sec,
                    "alpha_deg": a,
                    "side": side,
                    "model": config,
                    **residual_stats(x, values[config], cp),
                }
            )
        for i, r in enumerate(group):
            row = dict(r)
            for config, v in values.items():
                row["cp_" + config] = float(v[i]) if np.isfinite(v[i]) else None
            ok = row["cp_panel"] is not None
            row["delta_cp"] = row["cp_panel"] - r["cp_exp"] if ok else None
            row["status"] = "matched" if ok else "outside_midpoints"
            matched.append(row)
    return matched, scores
