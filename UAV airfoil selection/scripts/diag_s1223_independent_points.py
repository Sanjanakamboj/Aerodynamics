#!/usr/bin/env python3
"""Milestone 2 diagnostic: is S1223's collapsed convergence a real physical limit or a
sequential-warm-start artifact?

Reruns all 6 Reynolds numbers for S1223 with `independent_points=True` (fresh
boundary-layer INIT before every alpha) and compares convergence against the official
sequential-sweep M2 dataset. This is a diagnostic-only script: it does NOT overwrite or
feed into data/processed/ -- see docs and results/milestone2_dataset_report.md for how
its output is used.
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from uav_airfoil.geometry import load_airfoil  # noqa: E402
from uav_airfoil.parsing import parse_run  # noqa: E402
from uav_airfoil.xfoil_runner import run_polar_sweep  # noqa: E402

REYNOLDS_LIST = [1.0e5, 1.2e5, 1.5e5, 2.0e5, 2.5e5, 3.0e5]
ALPHAS = list(np.round(np.arange(-4.0, 16.01, 0.5), 2))
OUT_DIR = REPO_ROOT / "data" / "polars" / "raw" / "_s1223_independent_points_diagnostic"
OUT_CSV = REPO_ROOT / "data" / "processed" / "s1223_independent_points_diagnostic.csv"

official_summary = pd.read_csv(REPO_ROOT / "data" / "processed" / "summary_metrics.csv")
official_s1223 = official_summary[official_summary["airfoil"] == "s1223"].set_index("reynolds")

airfoil = load_airfoil("s1223")
rows = []
for re in REYNOLDS_LIST:
    work_dir = OUT_DIR / f"Re{re:.0f}"
    run = run_polar_sweep(
        airfoil, reynolds=re, alphas=ALPHAS, mach=0.0, ncrit=9.0, n_panels=200,
        work_dir=work_dir, timeout_s=240, independent_points=True,
    )
    parsed = parse_run(run)
    n_conv = len(parsed.converged_alphas)
    frac = parsed.convergence_fraction
    seq_frac = official_s1223.loc[re, "convergence_fraction"] if re in official_s1223.index else float("nan")
    print(f"Re={re:.1e}: independent-points {n_conv}/{len(ALPHAS)} converged ({frac:.0%}) "
          f"vs. sequential-sweep {seq_frac:.0%}")
    rows.append(dict(
        airfoil="s1223", reynolds=re,
        n_converged_independent=n_conv, n_requested=len(ALPHAS),
        convergence_fraction_independent=frac,
        convergence_fraction_sequential=seq_frac,
    ))
    if not parsed.data.empty:
        pts = parsed.data.copy()
        pts.insert(0, "reynolds", re)
        pts.to_csv(OUT_DIR / f"Re{re:.0f}" / "parsed_independent.csv", index=False)

pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
print(f"\nWrote {OUT_CSV.relative_to(REPO_ROOT)}")
