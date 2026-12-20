#!/usr/bin/env python3
"""Milestone 2 finalization: adopt the independent-points S1223 data as the official
dataset, replacing the sequential-sweep S1223 rows that were shown (by
diag_s1223_independent_points.py) to have collapsed due to boundary-layer warm-start
contamination rather than a real physical/Re-dependent limit.

This is a narrow, fully-documented, evidence-backed correction to ONE candidate's data
generation method (S1223 only; NACA2412/E387/SD7037 sequential-sweep results are
untouched) -- not a change to the Milestone 1 pipeline's default behavior. See
results/milestone2_dataset_report.md Section 4 for the diagnostic evidence.

Regenerates: data/processed/{points_dataset,summary_metrics,convergence_summary,
continuity_flags}.csv (S1223 rows only, other airfoils byte-identical), the S1223
diagnostic figures, and results/milestone2_dataset_report.md in full.
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd  # noqa: E402

import run_milestone2_dataset as m2  # noqa: E402
from uav_airfoil.parsing import ParsedPolar  # noqa: E402
from uav_airfoil.plotting import (  # noqa: E402
    plot_airfoil_re_overlay_full,
    plot_convergence_heatmap,
    plot_metric_vs_reynolds,
)
from uav_airfoil.xfoil_runner import PolarRunResult  # noqa: E402

PROCESSED_DIR = REPO_ROOT / "data" / "processed"
DIAG_DIR = REPO_ROOT / "data" / "polars" / "raw" / "_s1223_independent_points_diagnostic"
FIG_DIR = REPO_ROOT / "results" / "figures"


def load_diagnostic_parsed(reynolds: float) -> ParsedPolar:
    """Reconstruct a ParsedPolar from the diagnostic script's saved parsed CSV."""
    csv_path = DIAG_DIR / f"Re{reynolds:.0f}" / "parsed_independent.csv"
    data = pd.read_csv(csv_path).drop(columns=["reynolds"])
    converged = data["alpha"].tolist()
    missing = [a for a in m2.ALPHAS if a not in [round(x, 2) for x in converged]]
    fake_run = PolarRunResult(
        airfoil_name="s1223", reynolds=reynolds, mach=0.0, ncrit=9.0, n_panels=200,
        alphas_requested=m2.ALPHAS,
        polar_path=csv_path,  # not re-parsed; data already provided directly
        stdout="",  # diagnostic script's own stdout capture not needed downstream
    )
    return ParsedPolar(run=fake_run, data=data, converged_alphas=converged, missing_alphas=missing)


def main() -> None:
    points_df = pd.read_csv(PROCESSED_DIR / "points_dataset.csv")
    summary_df = pd.read_csv(PROCESSED_DIR / "summary_metrics.csv")
    continuity_df = pd.read_csv(PROCESSED_DIR / "continuity_flags.csv")

    # Drop the old sequential-sweep S1223 rows everywhere.
    points_df = points_df[points_df["airfoil"] != "s1223"].copy()
    summary_df = summary_df[summary_df["airfoil"] != "s1223"].copy()
    continuity_df = continuity_df[continuity_df["airfoil"] != "s1223"].copy()

    new_points = []
    new_summaries = []
    new_flags = []
    parsed_cache = {}
    for re in m2.REYNOLDS_LIST:
        parsed = load_diagnostic_parsed(re)
        parsed_cache[re] = parsed
        pts = parsed.data.copy()
        pts.insert(0, "airfoil", "s1223")
        pts.insert(1, "reynolds", re)
        pts["L_D"] = pts["CL"] / pts["CD"]
        new_points.append(pts)
        new_summaries.append(m2.summarize("s1223", re, parsed))
        new_flags.extend(m2.check_continuity("s1223", re, parsed))
        print(f"Re={re:.1e}: {len(parsed.converged_alphas)}/{len(m2.ALPHAS)} converged "
              f"({parsed.convergence_fraction:.0%}) [independent-points]")

    points_df = pd.concat([points_df] + new_points, ignore_index=True)
    summary_df = pd.concat([summary_df, pd.DataFrame(new_summaries)], ignore_index=True)
    summary_df["generation_method"] = summary_df.get(
        "generation_method", pd.Series(["sequential_sweep"] * len(summary_df))
    )
    summary_df.loc[summary_df["airfoil"] == "s1223", "generation_method"] = "independent_points"
    summary_df["generation_method"] = summary_df["generation_method"].fillna("sequential_sweep")
    continuity_df = pd.concat([continuity_df, pd.DataFrame(new_flags)], ignore_index=True)

    points_df.to_csv(PROCESSED_DIR / "points_dataset.csv", index=False)
    summary_df.to_csv(PROCESSED_DIR / "summary_metrics.csv", index=False)
    convergence_cols = ["airfoil", "reynolds", "n_requested", "n_converged",
                         "convergence_fraction", "missing_alphas", "generation_method"]
    summary_df[convergence_cols].to_csv(PROCESSED_DIR / "convergence_summary.csv", index=False)
    continuity_df.to_csv(PROCESSED_DIR / "continuity_flags.csv", index=False)

    # Regenerate S1223's overlay figure and the cross-airfoil metric-vs-Re / heatmap
    # figures so they reflect the corrected data.
    results = {re: parsed_cache[re].data for re in m2.REYNOLDS_LIST}
    plot_airfoil_re_overlay_full(
        results, "s1223 -- polars across Reynolds number (independent-points method)",
        FIG_DIR / "m2_s1223_re_overlay.png",
    )
    plot_convergence_heatmap(summary_df[["airfoil", "reynolds", "convergence_fraction"]],
                              FIG_DIR / "m2_convergence_heatmap.png")
    plot_metric_vs_reynolds(summary_df, "clmax", "$C_{l,max}$",
                             "CLmax vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_clmax_vs_re.png")
    plot_metric_vs_reynolds(summary_df, "cdmin", "$C_{d,min}$",
                             "CDmin vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_cdmin_vs_re.png")
    plot_metric_vs_reynolds(summary_df, "ld_max", "$(L/D)_{max}$",
                             "Max L/D vs. Reynolds number (data-quality trend, not ranking)",
                             FIG_DIR / "m2_ldmax_vs_re.png")

    print(f"\nUpdated dataset written to {PROCESSED_DIR.relative_to(REPO_ROOT)}/")
    print(f"Total points now: {len(points_df)}")
    print(f"S1223 mean convergence fraction (independent-points): "
          f"{summary_df[summary_df.airfoil=='s1223']['convergence_fraction'].mean():.0%}")


if __name__ == "__main__":
    main()
