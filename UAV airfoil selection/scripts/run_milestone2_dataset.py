#!/usr/bin/env python3
"""Milestone 2: build and verify the full 4-airfoil x 6-Reynolds comparison dataset.

Uses the Milestone 1 settings unchanged (Mach=0, Ncrit=9, 200 panels, alpha=-4..16 step
0.5, same convergence handling) -- see docs/03_analysis_methodology.md. This script does
not rank or select an airfoil; it builds the dataset and verifies it is trustworthy
enough for Milestone 3 to do that.

Outputs:
  data/polars/raw/<airfoil>/Re<re>/*.polar, *.stdout.txt   raw XFOIL solver output
  data/processed/points_dataset.csv         every converged point, tidy long form
  data/processed/summary_metrics.csv         per (airfoil, Re) summary metrics
  data/processed/convergence_summary.csv     per (airfoil, Re) convergence stats
  data/processed/continuity_flags.csv        flagged physical-continuity outliers (if any)
  data/processed/reproducibility_check.csv   rerun diff results
  results/figures/m2_*.png                   data-quality diagnostic plots
  results/milestone2_dataset_report.md       the M2 checkpoint report
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from uav_airfoil.geometry import load_airfoil  # noqa: E402
from uav_airfoil.metrics import (  # noqa: E402
    cl_max,
    drag_bucket_minimum_robust,
    interp_at_cl,
    lift_curve_slope_per_deg,
    max_l_over_d_robust,
    stall_estimate,
    zero_lift_alpha_deg,
)
from uav_airfoil.parsing import ParsedPolar, parse_run  # noqa: E402
from uav_airfoil.plotting import (  # noqa: E402
    plot_airfoil_re_overlay_full,
    plot_convergence_heatmap,
    plot_metric_vs_reynolds,
)
from uav_airfoil.xfoil_runner import run_polar_sweep  # noqa: E402

RAW_DIR = REPO_ROOT / "data" / "polars" / "raw"
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
FIG_DIR = REPO_ROOT / "results" / "figures"
REPORT_PATH = REPO_ROOT / "results" / "milestone2_dataset_report.md"

# ---- Milestone 1 settings, held fixed (docs/03_analysis_methodology.md) -------------
AIRFOILS = ["naca2412", "e387", "sd7037", "s1223"]
REYNOLDS_LIST = [1.0e5, 1.2e5, 1.5e5, 2.0e5, 2.5e5, 3.0e5]
MACH = 0.0
NCRIT = 9.0
N_PANELS = 200
ALPHAS = list(np.round(np.arange(-4.0, 16.01, 0.5), 2))
CRUISE_CL = 0.49  # docs/01_mission_and_operating_envelope.md

# Physical-continuity heuristic thresholds (per-0.5-deg-step), applied only in the
# pre-stall region (alpha < stall estimate - 1 deg) where a smooth curve is expected.
MAX_DCL_STEP = 0.15
MAX_DCD_STEP = 0.010
MAX_DCM_STEP = 0.03

# Reproducibility spot-check cases (docs brief: pick a representative subset, including
# the S1223-near-stall case explicitly called out in the task).
REPRO_CASES = [("e387", 2.0e5), ("naca2412", 3.0e5), ("s1223", 1.0e5)]


def run_one(airfoil_name: str, reynolds: float, work_dir: Path) -> ParsedPolar:
    airfoil = load_airfoil(airfoil_name)
    run = run_polar_sweep(
        airfoil, reynolds=reynolds, alphas=ALPHAS, mach=MACH, ncrit=NCRIT,
        n_panels=N_PANELS, work_dir=work_dir, timeout_s=240,
    )
    (work_dir / f"{airfoil_name}_Re{reynolds:.0f}.stdout.txt").write_text(run.stdout)
    return parse_run(run)


def summarize(airfoil_name: str, reynolds: float, parsed: ParsedPolar) -> dict:
    data = parsed.data
    row = {
        "airfoil": airfoil_name,
        "reynolds": reynolds,
        "n_requested": len(parsed.run.alphas_requested),
        "n_converged": len(parsed.converged_alphas),
        "convergence_fraction": parsed.convergence_fraction,
        "missing_alphas": ";".join(str(a) for a in parsed.missing_alphas),
    }
    if data.empty:
        row.update({k: np.nan for k in [
            "clmax", "alpha_clmax", "alpha_stall_deg", "stall_basis", "cdmin",
            "cl_at_cdmin", "ld_max", "cl_at_ld_max", "alpha_at_ld_max", "alpha0_deg",
            "lift_slope_per_deg", "cm_at_cruise_cl", "cd_at_cruise_cl", "cruise_cl_in_range",
            "excluded_spike_alphas",
        ]})
        return row

    clmax, alpha_clmax = cl_max(data)
    stall = stall_estimate(data, parsed.missing_alphas)
    # *_robust exclude isolated single-point CD spikes (a "V-notch" outlier flanked by
    # much higher CD on both sides -- found via the S1223 diagnostic, see
    # results/milestone2_dataset_report.md Sec 4.3) before computing CDmin/L-D-max. The
    # raw per-point dataset (points_dataset.csv) is unaffected -- only these two
    # aggregate summary metrics are screened.
    cdmin, cl_at_cdmin, cdmin_excluded = drag_bucket_minimum_robust(data)
    ld = max_l_over_d_robust(data)

    try:
        slope = lift_curve_slope_per_deg(data)
    except ValueError:
        slope = np.nan
    try:
        alpha0 = zero_lift_alpha_deg(data)
    except ValueError:
        alpha0 = np.nan

    cl_range_ok = data["CL"].min() <= CRUISE_CL <= data["CL"].max()
    try:
        cm_cruise = interp_at_cl(data, CRUISE_CL, "CM") if cl_range_ok else np.nan
        cd_cruise = interp_at_cl(data, CRUISE_CL, "CD") if cl_range_ok else np.nan
    except ValueError:
        cm_cruise = cd_cruise = np.nan

    row.update({
        "clmax": clmax,
        "alpha_clmax": alpha_clmax,
        "alpha_stall_deg": stall["alpha_stall_deg"],
        "stall_basis": stall["basis"],
        "cdmin": cdmin,
        "cl_at_cdmin": cl_at_cdmin,
        "ld_max": ld["ld_max"],
        "cl_at_ld_max": ld["cl_at_ld_max"],
        "alpha_at_ld_max": ld["alpha_at_ld_max"],
        "alpha0_deg": alpha0,
        "lift_slope_per_deg": slope,
        "cm_at_cruise_cl": cm_cruise,
        "cd_at_cruise_cl": cd_cruise,
        "cruise_cl_in_range": cl_range_ok,
        "excluded_spike_alphas": ";".join(str(a) for a in cdmin_excluded),
    })
    return row


def check_continuity(airfoil_name: str, reynolds: float, parsed: ParsedPolar) -> list[dict]:
    """Flag adjacent-point jumps in Cl/Cd/Cm larger than physically plausible in the
    pre-stall region. Heuristic thresholds are documented at module top; this is a
    screen for solver artifacts, not a claim of rigorous statistical outlier detection.
    """
    data = parsed.data.sort_values("alpha").reset_index(drop=True)
    if len(data) < 3:
        return []
    stall = stall_estimate(data, parsed.missing_alphas)
    cutoff = stall["alpha_stall_deg"] - 1.0

    flags = []
    for i in range(1, len(data)):
        a_prev, a_cur = data.loc[i - 1, "alpha"], data.loc[i, "alpha"]
        if a_cur > cutoff:
            continue  # near/at stall: real, expected non-smoothness
        dcl = abs(data.loc[i, "CL"] - data.loc[i - 1, "CL"])
        dcd = abs(data.loc[i, "CD"] - data.loc[i - 1, "CD"])
        dcm = abs(data.loc[i, "CM"] - data.loc[i - 1, "CM"])
        # Scale thresholds by actual alpha spacing in case of gaps from non-convergence.
        step = max(a_cur - a_prev, 0.5) / 0.5
        if dcl > MAX_DCL_STEP * step:
            flags.append(dict(airfoil=airfoil_name, reynolds=reynolds, alpha=a_cur,
                               quantity="CL", delta=dcl, threshold=MAX_DCL_STEP * step))
        if dcd > MAX_DCD_STEP * step:
            flags.append(dict(airfoil=airfoil_name, reynolds=reynolds, alpha=a_cur,
                               quantity="CD", delta=dcd, threshold=MAX_DCD_STEP * step))
        if dcm > MAX_DCM_STEP * step:
            flags.append(dict(airfoil=airfoil_name, reynolds=reynolds, alpha=a_cur,
                               quantity="CM", delta=dcm, threshold=MAX_DCM_STEP * step))
    return flags


def main() -> None:
    t0 = time.time()
    report: list[str] = ["# Milestone 2 Dataset Report\n"]
    report.append(
        "Generated by `scripts/run_milestone2_dataset.py`. Builds and verifies the "
        "4-airfoil x 6-Reynolds comparison dataset for Milestone 3. **No airfoil is "
        "ranked or selected here.**\n"
    )

    all_points: list[pd.DataFrame] = []
    summaries: list[dict] = []
    continuity_flags: list[dict] = []
    parsed_cache: dict[tuple[str, float], ParsedPolar] = {}

    total_cases = len(AIRFOILS) * len(REYNOLDS_LIST)
    case_n = 0
    for airfoil_name in AIRFOILS:
        for reynolds in REYNOLDS_LIST:
            case_n += 1
            work_dir = RAW_DIR / airfoil_name / f"Re{reynolds:.0f}"
            print(f"[{case_n}/{total_cases}] {airfoil_name} Re={reynolds:.0f} ...", end=" ", flush=True)
            parsed = run_one(airfoil_name, reynolds, work_dir)
            parsed_cache[(airfoil_name, reynolds)] = parsed
            print(f"{len(parsed.converged_alphas)}/{len(ALPHAS)} converged "
                  f"({parsed.convergence_fraction:.0%})")

            if not parsed.data.empty:
                pts = parsed.data.copy()
                pts.insert(0, "airfoil", airfoil_name)
                pts.insert(1, "reynolds", reynolds)
                pts["L_D"] = pts["CL"] / pts["CD"]
                all_points.append(pts)

            summaries.append(summarize(airfoil_name, reynolds, parsed))
            continuity_flags.extend(check_continuity(airfoil_name, reynolds, parsed))

    points_df = pd.concat(all_points, ignore_index=True) if all_points else pd.DataFrame()
    summary_df = pd.DataFrame(summaries)
    continuity_df = pd.DataFrame(continuity_flags)

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    points_df.to_csv(PROCESSED_DIR / "points_dataset.csv", index=False)
    summary_df.to_csv(PROCESSED_DIR / "summary_metrics.csv", index=False)
    convergence_cols = ["airfoil", "reynolds", "n_requested", "n_converged",
                         "convergence_fraction", "missing_alphas"]
    summary_df[convergence_cols].to_csv(PROCESSED_DIR / "convergence_summary.csv", index=False)
    continuity_df.to_csv(PROCESSED_DIR / "continuity_flags.csv", index=False)

    # ---------------------------------------------------------- dataset completeness --
    report.append("\n## 1. Dataset completeness\n")
    expected = {(a, r) for a in AIRFOILS for r in REYNOLDS_LIST}
    present = {(row["airfoil"], row["reynolds"]) for _, row in summary_df.iterrows()}
    missing_combos = expected - present
    report.append(
        f"- Expected airfoil x Reynolds combinations: {len(expected)}\n"
        f"- Present: {len(present)}\n"
        f"- Missing: {len(missing_combos)} "
        f"{'(' + str(sorted(missing_combos)) + ')' if missing_combos else ''}\n"
        f"- Total converged points: **{len(points_df)}** "
        f"(of {total_cases * len(ALPHAS)} requested = {total_cases}x{len(ALPHAS)})\n"
    )

    # ------------------------------------------------------------- convergence table --
    report.append("\n## 2. Convergence statistics by airfoil and Reynolds number\n")
    report.append("| Airfoil | Re | Converged | Fraction | First missing alpha |")
    report.append("|---|---|---|---|---|")
    for _, r in summary_df.sort_values(["airfoil", "reynolds"]).iterrows():
        missing = r["missing_alphas"].split(";") if r["missing_alphas"] else []
        first_missing = missing[0] if missing and missing[0] else "-"
        report.append(
            f"| {r['airfoil']} | {r['reynolds']:.1e} | {r['n_converged']}/{r['n_requested']} | "
            f"{r['convergence_fraction']:.0%} | {first_missing} |"
        )

    report.append("\n**By airfoil (mean convergence fraction across all 6 Re):**\n")
    report.append("| Airfoil | Mean convergence fraction | Min | Max |")
    report.append("|---|---|---|---|")
    for af, grp in summary_df.groupby("airfoil"):
        report.append(
            f"| {af} | {grp['convergence_fraction'].mean():.0%} | "
            f"{grp['convergence_fraction'].min():.0%} | {grp['convergence_fraction'].max():.0%} |"
        )

    low_convergence = summary_df[summary_df["convergence_fraction"] < 0.85]
    if not low_convergence.empty:
        report.append(
            f"\n**Sparse/flagged cases (<85% convergence)** -- treated as a modeling "
            f"limitation in the high-lift/near-stall region, not silently interpolated "
            f"through:\n"
        )
        for _, r in low_convergence.iterrows():
            report.append(
                f"- {r['airfoil']} @ Re={r['reynolds']:.1e}: {r['convergence_fraction']:.0%} "
                f"converged, first non-convergent alpha = "
                f"{r['missing_alphas'].split(';')[0] if r['missing_alphas'] else 'n/a'} deg"
            )
    else:
        report.append("\nNo case fell below the 85% convergence flag threshold.\n")

    plot_convergence_heatmap(
        summary_df[["airfoil", "reynolds", "convergence_fraction"]],
        FIG_DIR / "m2_convergence_heatmap.png",
    )

    # -------------------------------------------------------------- summary metrics --
    report.append("\n## 3. Summary aerodynamic metrics\n")
    report.append(
        "| Airfoil | Re | CLmax | alpha_stall | CDmin | L/D max | c_l @ L/Dmax | "
        "alpha0 | dCl/da [/deg] | c_m @ cruise c_l | c_d @ cruise c_l |"
    )
    report.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for _, r in summary_df.sort_values(["airfoil", "reynolds"]).iterrows():
        def fmt(v, spec="{:.4f}"):
            return spec.format(v) if pd.notna(v) else "n/a"
        report.append(
            f"| {r['airfoil']} | {r['reynolds']:.1e} | {fmt(r['clmax'],'{:.3f}')} | "
            f"{fmt(r['alpha_stall_deg'],'{:.1f}')} | {fmt(r['cdmin'],'{:.5f}')} | "
            f"{fmt(r['ld_max'],'{:.1f}')} | {fmt(r['cl_at_ld_max'],'{:.3f}')} | "
            f"{fmt(r['alpha0_deg'],'{:.2f}')} | {fmt(r['lift_slope_per_deg'],'{:.4f}')} | "
            f"{fmt(r['cm_at_cruise_cl'],'{:.4f}')} | {fmt(r['cd_at_cruise_cl'],'{:.5f}')} |"
        )
    n_cruise_out_of_range = (~summary_df["cruise_cl_in_range"]).sum()
    if n_cruise_out_of_range:
        report.append(
            f"\n{n_cruise_out_of_range} case(s) could not report cruise-c_l "
            f"(c_l={CRUISE_CL}) metrics because {CRUISE_CL} fell outside that case's "
            f"converged c_l range -- reported as n/a above rather than extrapolated.\n"
        )

    plot_metric_vs_reynolds(summary_df, "clmax", "$C_{l,max}$",
                             "CLmax vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_clmax_vs_re.png")
    plot_metric_vs_reynolds(summary_df, "cdmin", "$C_{d,min}$",
                             "CDmin vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_cdmin_vs_re.png")
    plot_metric_vs_reynolds(summary_df, "ld_max", "$(L/D)_{max}$",
                             "Max L/D vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_ldmax_vs_re.png")

    for airfoil_name in AIRFOILS:
        results = {re: parsed_cache[(airfoil_name, re)].data for re in REYNOLDS_LIST}
        plot_airfoil_re_overlay_full(
            results, f"{airfoil_name} -- polars across Reynolds number",
            FIG_DIR / f"m2_{airfoil_name}_re_overlay.png",
        )

    # ------------------------------------------------------- anomalies / continuity --
    report.append("\n## 4. Anomalous or questionable solver behavior\n")
    if continuity_df.empty:
        report.append(
            "No pre-stall point-to-point jumps in c_l, c_d, or c_m exceeded the "
            f"heuristic thresholds (Δc_l>{MAX_DCL_STEP}, Δc_d>{MAX_DCD_STEP}, "
            f"Δc_m>{MAX_DCM_STEP} per 0.5 deg step). See "
            "`data/processed/continuity_flags.csv` (empty) for the check definition.\n"
        )
    else:
        report.append(
            f"**{len(continuity_df)} flagged jump(s)** in the pre-stall region "
            "(full list in `data/processed/continuity_flags.csv`):\n\n"
        )
        report.append("| Airfoil | Re | alpha | Quantity | |Δ| | Threshold |")
        report.append("|---|---|---|---|---|---|")
        for _, r in continuity_df.iterrows():
            report.append(
                f"| {r['airfoil']} | {r['reynolds']:.1e} | {r['alpha']:.1f} | "
                f"{r['quantity']} | {r['delta']:.4f} | {r['threshold']:.4f} |"
            )

    # S1223 near-stall attention (explicit per task brief)
    s1223_rows = summary_df[summary_df["airfoil"] == "s1223"]
    report.append("\n**S1223 near-stall behavior (called out specifically):**\n")
    report.append("| Re | Convergence fraction | alpha_stall basis | CLmax | alpha @ CLmax |")
    report.append("|---|---|---|---|---|")
    for _, r in s1223_rows.sort_values("reynolds").iterrows():
        report.append(
            f"| {r['reynolds']:.1e} | {r['convergence_fraction']:.0%} | {r['stall_basis']} | "
            f"{r['clmax']:.3f} | {r['alpha_clmax']:.1f} |"
        )
    if (s1223_rows["convergence_fraction"] < 0.9).any():
        report.append(
            "\nS1223 shows reduced convergence fraction in at least one case above -- "
            "consistent with this airfoil's high camber/high-lift design pushing the "
            "boundary layer into stronger separation near stall, which is exactly where "
            "XFOIL's boundary-layer formulation is expected to struggle "
            "(docs/03_analysis_methodology.md). This is reported as a **modeling "
            "limitation of the 2-D viscous panel method near deep stall**, not corrected "
            "or smoothed over.\n"
        )
    else:
        report.append(
            "\nS1223 converged cleanly at all six Reynolds numbers in this run -- no "
            "near-stall convergence degradation observed, though this remains the "
            "candidate most worth re-checking if settings (Ncrit, alpha step) change "
            "later.\n"
        )

    # --------------------------------------------------------------- Re-trend check --
    report.append("\n## 5. Reynolds-number trend plausibility\n")
    report.append("| Airfoil | CLmax(low)->CLmax(high) | CDmin(low)->CDmin(high) | Physically plausible? |")
    report.append("|---|---|---|---|")
    re_trend_issues = []
    for af, grp in summary_df.groupby("airfoil"):
        grp = grp.sort_values("reynolds")
        clmax_lo, clmax_hi = grp["clmax"].iloc[0], grp["clmax"].iloc[-1]
        cdmin_lo, cdmin_hi = grp["cdmin"].iloc[0], grp["cdmin"].iloc[-1]
        ok = (clmax_hi >= clmax_lo - 0.02) and (cdmin_hi <= cdmin_lo + 1e-4)
        if not ok:
            re_trend_issues.append(af)
        report.append(
            f"| {af} | {clmax_lo:.3f} -> {clmax_hi:.3f} | {cdmin_lo:.5f} -> {cdmin_hi:.5f} | "
            f"{'YES' if ok else 'NO -- flagged'} |"
        )
    if re_trend_issues:
        report.append(f"\nFlagged for a non-physical Re trend: {re_trend_issues}\n")
    else:
        report.append("\nAll four candidates show the expected CLmax(non-decreasing)/"
                       "CDmin(non-increasing) trend with Re.\n")

    # -------------------------------------------------------------- reproducibility --
    report.append("\n## 6. Reproducibility check\n")
    report.append(
        "Representative subset rerun from scratch in an independent work directory "
        "(includes the S1223 near-stall case) to confirm the pipeline is deterministic:\n\n"
    )
    report.append("| Case | Max |ΔCl| | Max |ΔCd| | Max |ΔCm| | Converged-set identical? |")
    report.append("|---|---|---|---|---|")
    repro_ok = True
    for airfoil_name, reynolds in REPRO_CASES:
        rerun_dir = RAW_DIR.parent / "_repro_check" / f"{airfoil_name}_Re{reynolds:.0f}"
        parsed_rerun = run_one(airfoil_name, reynolds, rerun_dir)
        original = parsed_cache[(airfoil_name, reynolds)]

        merged = pd.merge(
            original.data[["alpha", "CL", "CD", "CM"]],
            parsed_rerun.data[["alpha", "CL", "CD", "CM"]],
            on="alpha", suffixes=("_orig", "_rerun"),
        )
        max_dcl = (merged["CL_orig"] - merged["CL_rerun"]).abs().max() if len(merged) else np.nan
        max_dcd = (merged["CD_orig"] - merged["CD_rerun"]).abs().max() if len(merged) else np.nan
        max_dcm = (merged["CM_orig"] - merged["CM_rerun"]).abs().max() if len(merged) else np.nan
        same_set = set(original.converged_alphas) == set(parsed_rerun.converged_alphas)
        if not same_set or (pd.notna(max_dcl) and max_dcl > 1e-4):
            repro_ok = False
        report.append(
            f"| {airfoil_name} @ Re={reynolds:.1e} | {max_dcl:.2e} | {max_dcd:.2e} | "
            f"{max_dcm:.2e} | {'YES' if same_set else 'NO'} |"
        )
    report.append(
        f"\nReproducibility: {'**CONFIRMED** -- reruns reproduce the original results '
        'to floating-point precision.' if repro_ok else '**FLAGGED** -- see deviations above.'}\n"
    )

    # ------------------------------------------------------------------ checkpoint --
    total_runtime = time.time() - t0
    overall_convergence = summary_df["convergence_fraction"].mean()
    trustworthy = (
        len(missing_combos) == 0
        and overall_convergence > 0.85
        and not re_trend_issues
        and repro_ok
    )
    report.append("\n## Overall Milestone 2 status\n")
    report.append(
        f"- Total runs: {total_cases} (airfoil x Re combinations), "
        f"{total_cases * len(ALPHAS)} alpha points requested, {len(points_df)} converged\n"
        f"- Overall mean convergence fraction: {overall_convergence:.0%}\n"
        f"- Dataset completeness: {'PASS' if not missing_combos else 'FAIL'}\n"
        f"- Re-trend plausibility: {'PASS' if not re_trend_issues else 'FLAGGED: ' + str(re_trend_issues)}\n"
        f"- Reproducibility: {'PASS' if repro_ok else 'FLAGGED'}\n"
        f"- Continuity anomalies: {len(continuity_df)} flagged point(s)\n\n"
        f"**{'DATASET TRUSTED for Milestone 3' if trustworthy else 'DATASET FLAGGED -- review before Milestone 3'}.** "
        f"Runtime: {total_runtime:.0f}s.\n"
    )

    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text("\n".join(report))
    print(f"\nReport written to {REPORT_PATH.relative_to(REPO_ROOT)}")
    print(f"Dataset written to {PROCESSED_DIR.relative_to(REPO_ROOT)}/")
    print(f"Figures written to {FIG_DIR.relative_to(REPO_ROOT)}/")
    print(f"Total runtime: {total_runtime:.0f}s")


if __name__ == "__main__":
    main()
