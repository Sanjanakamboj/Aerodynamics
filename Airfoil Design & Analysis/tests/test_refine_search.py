"""Verify that the extra direct lift checks cannot select the refined section."""

import hashlib
import json
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from geometry_generator.cst import CSTDesign
from optimization.search import OptimizationConfig, run_optimization

REFERENCE_SHA256 = "efb978d6fdbf44fe50097c2b15ccebeb00bac08cc6675ba952bf75388e47a457"
REYNOLDS = [150_000, 200_000, 250_000]
GRID = list(product(REYNOLDS, [0.39, 0.44, 0.49, 0.54, 0.59]))
EXTRA = sorted(
    set(product(range(150_000, 250_001, 25_000), [i / 1000 for i in range(390, 591, 25)]))
    - set(GRID)
)


def run_case(out, scenario):
    screens, sweeps, checks = defaultdict(list), defaultdict(list), defaultdict(list)
    shapes = {}

    def runner(req, timeout=20, *, target_cl=None):
        data = Path(req.airfoil).read_bytes()
        name = data.splitlines()[0].decode()
        first = shapes.setdefault(name, data)
        assert first == data
        reference = name == "RC 596"
        assert reference or name.startswith("RF ")
        re, panels = req.reynolds, req.n_panels
        if target_cl is not None and panels == 240:
            checks[name].append((re, target_cl))
            # Deliberately reverse the ranking from the 15 design conditions.
            cd = 0.008 if scenario == "retain" else 0.012
            if not reference and (re, target_cl) == (225_000, 0.44):
                raise RuntimeError("Failed direct lift solve")
        else:
            assert not checks, "Holdout checks must follow the search and verification"
            if target_cl is None:
                assert (panels, req.alpha_step) in {(200, 0.25), (240, 0.1)}
                sweeps[name].append((re, panels))
                alpha = np.arange(req.alpha_start, req.alpha_end + 1e-8, req.alpha_step).round(6)
                cl = (0.49 + 0.1 * alpha).round(6)
                ratios = np.full_like(cl, 0.90 if panels == 200 else 0.85)
                cm = np.full_like(cl, -0.08)
                if not reference and (re, panels) == (250_000, 240):
                    ratios[cl == 0.59] = 1.10 if scenario == "retain" else 1.05
                    if scenario == "fail":
                        cm[cl == 0.44] = -0.12
                cd = (0.010 if panels == 200 else 0.011) * (1 if reference else ratios)
                return pd.DataFrame({"alpha": alpha, "CL": cl, "CD": cd, "CM": cm})
            assert panels == 160
            screens[name].append((re, target_cl))
            cd = 0.008
        return pd.DataFrame(
            {
                "alpha": [10 * (target_cl - 0.49)],
                "CL": [target_cl],
                "CD": [0.010 if reference else cd],
                "CM": [-0.08],
            }
        )

    cfg = OptimizationConfig(mode="refine", baseline="RC596", de_maxiter=1)
    result = run_optimization(cfg, out, polar_runner=runner)
    saved = json.loads((out / "summary.json").read_text())
    assert saved["winner"] == result["winner"]
    assert hashlib.sha256((out / "baseline.dat").read_bytes()).hexdigest() == REFERENCE_SHA256
    assert (out / "baseline.dat").read_bytes() == shapes["RC 596"]
    if saved["winner"]:
        assert (out / "best.dat").read_bytes() == shapes[saved["winner"]["name"]]
    assert len(sweeps) > 1
    for name, calls in sweeps.items():
        assert sorted(calls) == list(product(REYNOLDS, [200, 240]))
        assert sorted(screens[name]) == GRID
    return saved, checks


@pytest.mark.parametrize("scenario", ["select", "retain"])
def test_refinement_keeps_holdout_separate_from_selection(tmp_path, scenario):
    result, checks = run_case(tmp_path, scenario)
    winner, challenger = result["winner"], result["verified_finalists"][0]
    assert challenger["name"].startswith("RF ")
    if scenario == "select":
        assert winner == challenger and winner["score"] == pytest.approx(0.98)
    else:
        assert winner["name"] == "RC 596" and challenger["score"] > 1
        assert len(pd.read_csv(tmp_path / "challenger_points.csv")) == 15
    assert len(pd.read_csv(tmp_path / "points.csv")) == 15
    regenerated = tmp_path / "regenerated.dat"
    CSTDesign(winner["name"], **winner["cst"]).geometry().export_dat(regenerated)
    assert regenerated.read_bytes() == (tmp_path / "best.dat").read_bytes()

    report = result["holdout"]
    assert report["baseline"] == "RC 596" and report["candidate"] == challenger["name"]
    assert report["panels"] == 240
    assert set(checks) == {"RC 596", challenger["name"]}
    assert all(sorted(calls) == EXTRA for calls in checks.values())
    counts = report["counts"]
    assert (counts["total"], counts["compared"], counts["missing"]) == (30, 29, 1)
    assert counts["candidate_wins" if scenario == "retain" else "baseline_wins"] == 29
    paired = pd.read_csv(tmp_path / "holdout.csv")
    assert sorted(zip(paired.reynolds, paired.cl, strict=True)) == EXTRA
    missing = paired[paired.reduction_pct.isna()]
    assert list(zip(missing.reynolds, missing.cl, strict=True)) == [(225_000, 0.44)]


def test_refinement_skips_holdout_when_no_challenger_passes(tmp_path):
    result, checks = run_case(tmp_path, "fail")
    assert not checks and not result["verified_finalists"]
    assert result["winner"] is None
    assert not (tmp_path / "best.dat").exists()
