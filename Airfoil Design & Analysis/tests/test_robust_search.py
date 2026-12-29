"""Exercise the 15-condition optimizer with synthetic solver responses."""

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

REFERENCE_SHA256 = "5a2777a75653094a0009b3d86b5b568c4cef3c35c23b6cdd886d99d3cab95e69"
REYNOLDS = [150_000, 200_000, 250_000]
LIFTS = [0.39, 0.44, 0.49, 0.54, 0.59]
GRID = list(product(REYNOLDS, LIFTS))


def run_case(out, scenario):
    screens, sweeps = defaultdict(list), defaultdict(list)

    def runner(req, timeout=20, *, target_cl=None):
        name = Path(req.airfoil).read_text().splitlines()[0]
        reference = name == "MP 1227"
        re, panels = req.reynolds, req.n_panels
        if target_cl is not None:
            assert panels == 160
            screens[name].append((re, target_cl))
            if scenario == "screen" and not reference and (re, target_cl) == (150_000, 0.44):
                raise RuntimeError("No lift solution")
            return pd.DataFrame(
                {
                    "alpha": [10 * (target_cl - 0.49)],
                    "CL": [target_cl],
                    "CD": [0.010 if reference else 0.008],
                    "CM": [-0.08],
                }
            )

        assert (panels, req.alpha_step) in {(200, 0.25), (240, 0.1)}
        sweeps[name].append((re, panels))
        alpha = np.arange(req.alpha_start, req.alpha_end + 1e-8, req.alpha_step).round(6)
        cl = (0.49 + 0.1 * alpha).round(6)
        cd = np.full_like(cl, (0.010 if panels == 200 else 0.011) * 200_000 / re)
        cm = np.full_like(cl, -0.08)
        if not reference:
            # Every candidate looks good in screening. The verification sweeps decide.
            ratios = np.full_like(cl, 0.9 if panels == 200 else 0.85)
            if (re, panels) == (250_000, 240):
                # Both cases improve mean drag. Only the smaller spike beats the reference.
                ratios[cl == 0.59] = 1.10 if scenario == "worse" else 1.05
            if scenario == "moment" and (re, panels) == (150_000, 240):
                cm[cl == 0.54] = -0.12
            cd *= ratios
        df = pd.DataFrame({"alpha": alpha, "CL": cl, "CD": cd, "CM": cm})
        if (re, panels) == (250_000, 200) and (
            (scenario == "reference" and reference) or (scenario == "gap" and not reference)
        ):
            return df[df.CL != 0.39]
        return df

    cfg = OptimizationConfig(mode="robust", baseline="MP1227", de_maxiter=1)
    result = run_optimization(cfg, out, polar_runner=runner)
    saved = json.loads((out / "summary.json").read_text())
    assert saved["reynolds_grid"] == REYNOLDS and saved["targets"] == LIFTS
    assert result["winner"] == saved["winner"]
    assert hashlib.sha256((out / "baseline.dat").read_bytes()).hexdigest() == REFERENCE_SHA256
    return saved["winner"], screens, sweeps


def test_robust_score_uses_worse_mesh_ratio_at_each_condition(tmp_path):
    winner, screens, sweeps = run_case(tmp_path, "mixed")
    assert winner["score"] == pytest.approx(0.98)  # (mean 0.91 + worst 1.05) / 2
    assert winner["all_points_improved"] is False
    assert [(p["reynolds"], p["cl"]) for p in winner["points"]] == GRID
    assert {"MP 1227", winner["name"]} <= sweeps.keys()
    for name, calls in sweeps.items():
        assert sorted(calls) == list(product(REYNOLDS, [200, 240]))
        assert sorted(screens[name]) == GRID

    paired = pd.read_csv(tmp_path / "points.csv").sort_values(["reynolds", "cl"])
    assert list(zip(paired.reynolds, paired.cl, strict=True)) == GRID
    assert paired.worst_ratio.tolist() == pytest.approx([0.90] * 14 + [1.05])
    assert paired.refined_reduction_pct.iloc[-1] == pytest.approx(-5)
    regenerated = tmp_path / "regenerated.dat"
    CSTDesign(winner["name"], **winner["cst"]).geometry().export_dat(regenerated)
    assert regenerated.read_bytes() == (tmp_path / "best.dat").read_bytes()


def test_robust_retains_better_reference_after_verifying_challengers(tmp_path):
    winner, _, sweeps = run_case(tmp_path, "worse")
    assert len(sweeps) > 1
    assert winner["name"] == "MP 1227" and winner["score"] == pytest.approx(1)
    assert (tmp_path / "best.dat").read_bytes() == (tmp_path / "baseline.dat").read_bytes()


@pytest.mark.parametrize("failure", ["screen", "gap", "moment", "reference"])
def test_one_bad_off_center_condition_blocks_selection(tmp_path, failure):
    winner, screens, sweeps = run_case(tmp_path, failure)
    if failure == "screen":
        assert len(screens) > 1
    elif failure == "reference":
        assert (250_000, 200) in sweeps["MP 1227"]
    else:
        assert len(sweeps) > 1
    assert winner is None
    assert not (tmp_path / "best.dat").exists()
