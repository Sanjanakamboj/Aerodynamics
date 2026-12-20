"""Aerodynamic metrics computed from a single converged polar.

The functions above the "Milestone 2" marker are the original Milestone 1 sanity-check
set and are unchanged. Everything below it is the broader per-(airfoil, Re) summary
metric set needed to build the Milestone 2 comparison dataset (docs/04_selection_criteria.md);
none of it selects or ranks airfoils -- that is Milestone 3/4.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def lift_curve_slope_per_deg(
    data: pd.DataFrame, alpha_lo: float = -2.0, alpha_hi: float = 6.0
) -> float:
    """Least-squares slope dCl/dalpha [per degree] over a linear-region alpha window.

    Default window (-2 deg, 6 deg) is chosen to sit well below stall for every candidate
    airfoil in this study while still spanning enough points for a stable fit.
    """
    subset = data[(data["alpha"] >= alpha_lo) & (data["alpha"] <= alpha_hi)]
    if len(subset) < 3:
        raise ValueError(
            f"Only {len(subset)} points in [{alpha_lo}, {alpha_hi}] deg -- need >=3 for "
            "a meaningful linear fit."
        )
    slope, _intercept = np.polyfit(subset["alpha"], subset["CL"], 1)
    return float(slope)


def zero_lift_alpha_deg(data: pd.DataFrame, alpha_lo: float = -4.0, alpha_hi: float = 4.0) -> float:
    """Alpha at CL = 0, from a linear fit over the given window (interpolation/extrapolation)."""
    subset = data[(data["alpha"] >= alpha_lo) & (data["alpha"] <= alpha_hi)]
    if len(subset) < 3:
        raise ValueError(
            f"Only {len(subset)} points in [{alpha_lo}, {alpha_hi}] deg -- need >=3 for "
            "a meaningful linear fit."
        )
    slope, intercept = np.polyfit(subset["alpha"], subset["CL"], 1)
    if slope == 0:
        raise ValueError("Degenerate zero slope in zero-lift-alpha fit window.")
    return float(-intercept / slope)


def cl_max(data: pd.DataFrame) -> tuple[float, float]:
    """(CLmax, alpha at CLmax) from the converged polar points actually returned by XFOIL.

    This is a lower-bound estimate of the true CLmax whenever XFOIL fails to converge
    right at/after the real stall point (common, and expected -- see
    docs/05_verification_plan.md) -- i.e. the reported CLmax can only be <= the true one.
    """
    if data.empty:
        raise ValueError("Empty polar: cannot compute CLmax.")
    idx = data["CL"].idxmax()
    return float(data.loc[idx, "CL"]), float(data.loc[idx, "alpha"])


def drag_bucket_minimum(data: pd.DataFrame) -> tuple[float, float]:
    """(CDmin, CL at CDmin) -- the bottom of the drag polar / 'laminar bucket'."""
    if data.empty:
        raise ValueError("Empty polar: cannot compute drag minimum.")
    idx = data["CD"].idxmin()
    return float(data.loc[idx, "CD"]), float(data.loc[idx, "CL"])


def l_over_d_at_cl(data: pd.DataFrame, cl_target: float) -> float:
    """L/D at a target CL via linear interpolation of the (CL-sorted) polar.

    Raises ValueError if cl_target is outside the converged data's CL range -- an
    extrapolated L/D at an unconverged/unmeasured condition is not something this
    project reports.
    """
    sorted_df = data.sort_values("CL")
    cl = sorted_df["CL"].to_numpy()
    cd = sorted_df["CD"].to_numpy()
    if cl_target < cl.min() or cl_target > cl.max():
        raise ValueError(
            f"cl_target={cl_target:.3f} outside converged data range "
            f"[{cl.min():.3f}, {cl.max():.3f}]."
        )
    cd_at_target = float(np.interp(cl_target, cl, cd))
    return cl_target / cd_at_target


# --------------------------------------------------------------------- Milestone 2 ---


def interp_at_cl(data: pd.DataFrame, cl_target: float, column: str) -> float:
    """Linearly interpolate `column` at a target CL, restricted to the converged range.

    Generalizes the interpolation logic behind l_over_d_at_cl to any polar column
    (CD, CM, ...). Raises ValueError if cl_target falls outside the converged CL range --
    consistent with this project's policy of not reporting values extrapolated past what
    XFOIL actually converged on.
    """
    sorted_df = data.sort_values("CL")
    cl = sorted_df["CL"].to_numpy()
    y = sorted_df[column].to_numpy()
    if cl_target < cl.min() or cl_target > cl.max():
        raise ValueError(
            f"cl_target={cl_target:.3f} outside converged data range "
            f"[{cl.min():.3f}, {cl.max():.3f}]."
        )
    return float(np.interp(cl_target, cl, y))


def max_l_over_d(data: pd.DataFrame) -> dict:
    """Peak L/D among converged points, and where it occurs.

    Evaluated only at the discrete converged alpha points actually returned by XFOIL
    (alpha step 0.5 deg -- see docs/03_analysis_methodology.md), not a continuous
    interpolation, so the reported peak is a slight (sub-0.5-deg-resolution)
    underestimate of the true smooth-curve maximum. That is an acceptable, documented
    approximation for a comparison metric.
    """
    if data.empty:
        raise ValueError("Empty polar: cannot compute L/D.")
    ld = data["CL"] / data["CD"]
    idx = ld.idxmax()
    return {
        "ld_max": float(ld.loc[idx]),
        "cl_at_ld_max": float(data.loc[idx, "CL"]),
        "alpha_at_ld_max": float(data.loc[idx, "alpha"]),
    }


def stall_estimate(data: pd.DataFrame, missing_alphas: list[float]) -> dict:
    """Conservative stall-angle estimate combining two independent signals.

    Signal 1: the alpha at which the converged CL curve peaks (cl_max). This alone can
    overstate the usable range if XFOIL happens to converge one point past the true
    physical stall break.
    Signal 2: the first alpha (above the CLmax point) at which XFOIL's viscous solution
    stopped converging at all -- itself a stall/separation signature (docs/05).

    Returns whichever is more conservative (lower), tagged with which signal drove it,
    so a downstream reader can see whether "stall" here means "the lift curve turned
    over" or "the solver gave up" -- these are related but not identical, and conflating
    them silently would overstate confidence for airfoils where convergence quality near
    stall is poor (S1223 is the case to watch, per this milestone's brief).
    """
    clmax, alpha_clmax = cl_max(data)
    candidates_above = [a for a in missing_alphas if a >= alpha_clmax]
    if candidates_above:
        first_missing = min(candidates_above)
        # Only prefer the non-convergence signal if it's closer to the CLmax point than
        # the linear alpha step is wide -- otherwise a late, isolated non-convergent
        # point far past a clean CLmax is more likely a stray solver hiccup than the
        # real stall boundary.
        if first_missing - alpha_clmax <= 2.0:
            return {
                "alpha_stall_deg": float(first_missing),
                "basis": "first_non_convergence",
                "clmax_alpha_deg": float(alpha_clmax),
            }
    return {
        "alpha_stall_deg": float(alpha_clmax),
        "basis": "clmax_point",
        "clmax_alpha_deg": float(alpha_clmax),
    }


def detect_isolated_spikes(data: pd.DataFrame, column: str = "CD", rel_threshold: float = 0.35) -> list[float]:
    """Flag interior points that are a "V-notch" outlier against both neighbors --
    e.g. one CD value that dips far below both adjacent points and then recovers, which
    a real, physically continuous boundary-layer solution should not do.

    Found via Milestone 2's S1223 diagnostic: a single spurious low-CD point at one
    alpha (flanked by much higher CD on both sides) was corrupting that case's CDmin and
    L/D-max summary metrics. This is a narrow, symmetric-neighbor check (not a general
    outlier detector) -- it flags column[i] only when it sits far outside the range
    spanned by its immediate neighbors on both sides, which a smooth boundary-layer
    solution should not do even through a real drag-bucket transition.
    """
    sorted_df = data.sort_values("alpha").reset_index(drop=True)
    flagged: list[float] = []
    for i in range(1, len(sorted_df) - 1):
        prev_v = sorted_df.loc[i - 1, column]
        cur_v = sorted_df.loc[i, column]
        next_v = sorted_df.loc[i + 1, column]
        neighbor_min = min(prev_v, next_v)
        if neighbor_min <= 0:
            continue
        # Flag only a dip (cur far below both neighbors), matching the observed failure
        # mode (an anomalously LOW CD, i.e. non-physically low drag) -- not a rise,
        # which is what a real local drag-bucket edge looks like.
        if cur_v < neighbor_min * (1 - rel_threshold) and cur_v < prev_v and cur_v < next_v:
            flagged.append(float(sorted_df.loc[i, "alpha"]))
    return flagged


def drag_bucket_minimum_robust(data: pd.DataFrame) -> tuple[float, float, list[float]]:
    """drag_bucket_minimum, but excluding any alpha flagged by detect_isolated_spikes.

    Returns (CDmin, CL at CDmin, excluded_alphas) so callers can report what, if
    anything, was excluded -- the raw per-point dataset is never modified, only this
    aggregate metric.
    """
    spikes = detect_isolated_spikes(data, column="CD")
    clean = data[~data["alpha"].isin(spikes)]
    if clean.empty:
        raise ValueError("All points excluded as spikes -- cannot compute CDmin.")
    cdmin, cl_at_cdmin = drag_bucket_minimum(clean)
    return cdmin, cl_at_cdmin, spikes


def max_l_over_d_robust(data: pd.DataFrame) -> dict:
    """max_l_over_d, but excluding any alpha flagged by detect_isolated_spikes (CD)."""
    spikes = detect_isolated_spikes(data, column="CD")
    clean = data[~data["alpha"].isin(spikes)]
    if clean.empty:
        raise ValueError("All points excluded as spikes -- cannot compute L/D.")
    result = max_l_over_d(clean)
    result["excluded_alphas"] = spikes
    return result
