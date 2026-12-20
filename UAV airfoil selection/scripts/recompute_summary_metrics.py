#!/usr/bin/env python3
"""Recompute data/processed/summary_metrics.csv from the existing
data/processed/points_dataset.csv + convergence_summary.csv, without re-running XFOIL.

Used after a metrics-only change (e.g. adding the isolated-CD-spike screen) so the
summary table picks up the fix without repeating the (expensive) solver sweep.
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
from uav_airfoil.xfoil_runner import PolarRunResult  # noqa: E402

PROCESSED_DIR = REPO_ROOT / "data" / "processed"

points_df = pd.read_csv(PROCESSED_DIR / "points_dataset.csv")
old_summary = pd.read_csv(PROCESSED_DIR / "summary_metrics.csv")

rows = []
for (airfoil, reynolds), grp in points_df.groupby(["airfoil", "reynolds"]):
    data = grp.drop(columns=["airfoil", "reynolds", "L_D"])
    old_row = old_summary[(old_summary.airfoil == airfoil) & (old_summary.reynolds == reynolds)].iloc[0]
    missing = old_row["missing_alphas"].split(";") if isinstance(old_row["missing_alphas"], str) and old_row["missing_alphas"] else []
    missing = [float(a) for a in missing if a]
    fake_run = PolarRunResult(
        airfoil_name=airfoil, reynolds=reynolds, mach=0.0, ncrit=9.0, n_panels=200,
        alphas_requested=m2.ALPHAS, polar_path=Path("unused"), stdout="",
    )
    parsed = ParsedPolar(run=fake_run, data=data, converged_alphas=grp["alpha"].tolist(), missing_alphas=missing)
    row = m2.summarize(airfoil, reynolds, parsed)
    row["generation_method"] = old_row.get("generation_method", "sequential_sweep")
    rows.append(row)

new_summary = pd.DataFrame(rows)
new_summary.to_csv(PROCESSED_DIR / "summary_metrics.csv", index=False)

convergence_cols = ["airfoil", "reynolds", "n_requested", "n_converged",
                     "convergence_fraction", "missing_alphas", "generation_method"]
new_summary[convergence_cols].to_csv(PROCESSED_DIR / "convergence_summary.csv", index=False)

# Report what changed vs. the old summary (should only be S1223 @ Re=3.0e5's CDmin/ld_max).
merged = old_summary.merge(new_summary, on=["airfoil", "reynolds"], suffixes=("_old", "_new"))
changed = merged[(merged["cdmin_old"] - merged["cdmin_new"]).abs() > 1e-9]
print("Rows with changed CDmin/ld_max after the isolated-spike screen:")
print(changed[["airfoil", "reynolds", "cdmin_old", "cdmin_new", "ld_max_old", "ld_max_new"]].to_string(index=False))
