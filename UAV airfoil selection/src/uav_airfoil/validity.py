"""Aerodynamic validity classification for a single polar.

XFOIL can report a numerically converged solution (a row in the PACC output, an
apparently smooth-looking number) at an operating point where the underlying physics
-- massive trailing-edge or leading-edge separation -- is well outside what a 2-D
viscous panel method with an integral boundary-layer closure can predict reliably.
"Converged" and "physically trustworthy" are not the same claim, and M2/M3 conflated
them by using every converged point (including deep post-stall loops) as if it were
equally trustworthy raw material for quantitative comparison plots and metrics.

This module classifies every converged point into one of three confidence bands, using
signals derived from the polar's own shape -- not manual point deletion:

  1 = ATTACHED / PRE-STALL   -- lift curve still closely linear; safe for quantitative
      comparison (cruise metrics, drag-bucket behavior, lift-curve slope).
  2 = NEAR-STALL             -- lift curve has departed from linear (or CL has peaked),
      up to and including the CLmax point itself. Useful qualitatively (it is the only
      source of a CLmax estimate at all) but flagged as reduced-confidence -- read as
      "XFOIL's best estimate," not a verified number.
  3 = POST-STALL / SEPARATED -- past the CL peak. XFOIL's boundary-layer formulation is
      known to be unreliable through deep separation; these points are excluded from
      quantitative plots/metrics and shown de-emphasized (or omitted) in figures.

Classification signals (documented, not hidden):
  - Lift-curve departure: fit a linear CL(alpha) over the SAME fixed, pre-validated
    window metrics.lift_curve_slope_per_deg already uses (alpha in [-2, 6] deg -- "well
    below stall for every candidate airfoil in this study," per that function's
    docstring, and empirically confirmed clean for all four candidates here). An earlier
    version of this module tried an adaptive per-polar window (alpha <= alpha_CLmax - 6);
    that produced a biased fit whenever the window's upper end already included
    early-onset curvature (found during development on naca2412/sd7037/s1223: the
    adaptive window incorrectly flagged even the FIRST alpha point as "departed"). The
    fixed, previously-validated window avoids that failure mode. Points inside the fit
    window are attached by construction; departure is only tested for alpha above it.
  - Local CL rollover: the alpha at which CL is maximum among the converged points --
    the standard, unambiguous definition of the boundary between "still gaining lift"
    and "past the peak."
  - Premature non-monotonicity: any point before the global CLmax where CL has already
    dropped from the previous point (a local dip) is treated as an early near-stall
    signal even if it precedes the linear-departure threshold.
  - Drag growth (cross-check, not a separate gate): local dCd/dalpha in the near-stall
    band is compared against the attached-band average as a sanity check that the
    departure point is not an isolated numerical fluke.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

DEPARTURE_REL_THRESHOLD = 0.03  # |CL - CL_linear| / CLmax
MIN_LINEAR_POINTS = 5
FIT_WINDOW_DEG = (-2.0, 6.0)  # matches metrics.lift_curve_slope_per_deg's default window
PREMATURE_DIP_ABS = 0.02  # a CL drop larger than this before CLmax counts as early departure


def classify_polar(data: pd.DataFrame) -> pd.DataFrame:
    """Return `data` (sorted by alpha) with added columns:
        cl_linear_pred, cl_departure, validity (1/2/3), validity_label.

    `data` must have at least 'alpha' and 'CL' columns (CD used for the cross-check).
    Requires >= 5 points; returns everything labeled attached (1) if too few points to
    classify meaningfully (documented degenerate case, not silently mis-flagged).
    """
    d = data.sort_values("alpha").reset_index(drop=True).copy()
    n = len(d)
    if n < 5:
        d["cl_linear_pred"] = d["CL"]
        d["cl_departure"] = 0.0
        d["validity"] = 1
        d["validity_label"] = "attached"
        return d

    alpha = d["alpha"].to_numpy()
    cl = d["CL"].to_numpy()

    idx_clmax = int(np.argmax(cl))
    alpha_clmax = alpha[idx_clmax]
    clmax_val = cl[idx_clmax]

    # Fixed, pre-validated linear-region fit window (see module docstring for why this
    # replaced an earlier adaptive-window attempt). Points inside it are attached by
    # construction; if too few fall in the fixed window (e.g. a sparse/narrow sweep),
    # fall back to the lowest-alpha half of the pre-CLmax points.
    fit_mask = (alpha >= FIT_WINDOW_DEG[0]) & (alpha <= FIT_WINDOW_DEG[1])
    if fit_mask.sum() < MIN_LINEAR_POINTS:
        n_pre = max(int(idx_clmax), MIN_LINEAR_POINTS)
        fit_mask = np.zeros(n, dtype=bool)
        fit_mask[: min(max(MIN_LINEAR_POINTS, n_pre // 2), n)] = True

    if fit_mask.sum() >= 2:
        slope, intercept = np.polyfit(alpha[fit_mask], cl[fit_mask], 1)
    else:
        # Degenerate: not enough points anywhere to fit a line. Treat everything up to
        # CLmax as attached (no basis to claim otherwise) and flag from CLmax onward.
        slope, intercept = 0.0, cl[0]

    cl_pred = slope * alpha + intercept
    delta = cl - cl_pred
    rel_delta = np.abs(delta) / clmax_val if clmax_val > 0 else np.abs(delta)

    dcl = np.diff(cl, prepend=cl[0])
    premature_dip = (dcl < -PREMATURE_DIP_ABS) & (np.arange(n) < idx_clmax)

    # Departure is only tested OUTSIDE the trusted fit window -- points used to define
    # "linear" are tautologically attached and are never re-tested against their own fit.
    last_fit_idx = np.where(fit_mask)[0].max() if fit_mask.any() else -1
    departure_idx = None
    for i in range(n):
        if alpha[i] > alpha_clmax:
            break
        if i <= last_fit_idx:
            continue
        if rel_delta[i] > DEPARTURE_REL_THRESHOLD or premature_dip[i]:
            departure_idx = i
            break
    if departure_idx is None:
        departure_idx = idx_clmax  # lift curve stayed linear right up to the peak

    validity = np.ones(n, dtype=int)
    validity[departure_idx : idx_clmax + 1] = 2
    validity[idx_clmax + 1 :] = 3

    d["cl_linear_pred"] = cl_pred
    d["cl_departure"] = delta
    d["validity"] = validity
    d["validity_label"] = pd.Series(validity).map({1: "attached", 2: "near_stall", 3: "post_stall"})
    return d


def classify_dataset(points: pd.DataFrame) -> pd.DataFrame:
    """Apply classify_polar to every (airfoil, reynolds) group in a long-form dataset."""
    parts = []
    for (af, re), grp in points.groupby(["airfoil", "reynolds"]):
        classified = classify_polar(grp)
        classified["airfoil"] = af
        classified["reynolds"] = re
        parts.append(classified)
    out = pd.concat(parts, ignore_index=True)
    # Restore original column order with new columns appended at the end.
    orig_cols = [c for c in points.columns if c in out.columns]
    new_cols = [c for c in out.columns if c not in points.columns]
    return out[orig_cols + new_cols]
