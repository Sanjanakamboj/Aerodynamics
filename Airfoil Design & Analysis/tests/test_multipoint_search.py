"""Multipoint integration tests using real CST coordinates and synthetic XFOIL responses."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from geometry_generator.cst import CSTDesign
from optimization.search import OptimizationConfig, run_optimization

REFERENCE_SHA256 = "cdaa2eab6d5228eb86124792341ed82e0278ed2eeab51e7467863c0dd1706b2a"
LIFTS = [0.39, 0.44, 0.49, 0.54, 0.59]


def run_case(out, scenario):
    cfg = OptimizationConfig(mode="multipoint", baseline="CST638", de_maxiter=1)
    screens, sweeps = defaultdict(list), defaultdict(list)

    def runner(req, timeout=20, *, target_cl=None):
        name = Path(req.airfoil).read_text().splitlines()[0]
        ref = name == "CST 638"
        if target_cl is not None:
            assert req.n_panels == 160
            screens[name].append(target_cl)
            if scenario == "screen" and not ref and np.isclose(target_cl, 0.44):
                raise RuntimeError("No lift solution")
            # All candidates look better than the reference during screening.
            return pd.DataFrame(
                {
                    "alpha": [10 * (target_cl - 0.49)],
                    "CL": [target_cl],
                    "CD": [0.010 if ref else 0.008],
                    "CM": [-0.08],
                }
            )

        panels = req.n_panels
        sweeps[name].append(panels)
        assert (panels, req.alpha_step) in {(200, 0.25), (240, 0.1)}
        alpha = np.arange(req.alpha_start, req.alpha_end + 1e-8, req.alpha_step).round(6)
        cl = (0.49 + 0.1 * alpha).round(6)
        cd = np.full_like(cl, 0.010 if panels == 200 else 0.011)
        cm = np.full_like(cl, -0.08)
        if not ref:
            if scenario == "mixed":
                # Alternate which mesh gives the larger ratio. The last lift gets worse.
                ratios = (
                    [0.9, 0.84, 0.9, 0.84, 0.9] if panels == 200 else [0.84, 0.9, 0.84, 0.9, 1.05]
                )
                cd *= np.interp(cl, LIFTS, ratios)
            else:
                cd *= 1.1 if scenario == "worse" else 0.9
            if scenario == "moment" and panels == 240:
                cm[cl == 0.54] = -0.12
        df = pd.DataFrame({"alpha": alpha, "CL": cl, "CD": cd, "CM": cm})
        if (scenario == "reference" and ref and panels == 240) or (
            scenario == "gap" and not ref and panels == 200
        ):
            return df[df.CL != 0.39]
        return df

    result = run_optimization(cfg, out, polar_runner=runner)
    saved = json.loads((out / "summary.json").read_text())
    assert result["winner"] == saved["winner"]
    assert hashlib.sha256((out / "baseline.dat").read_bytes()).hexdigest() == REFERENCE_SHA256
    return saved["winner"], screens, sweeps


def test_multipoint_matches_each_mesh_before_aggregating(tmp_path):
    winner, screens, sweeps = run_case(tmp_path, "mixed")
    assert winner["score"] == pytest.approx(0.99)  # (mean 0.93 + worst 1.05) / 2
    assert winner["all_points_improved"] is False
    points = winner["points"]
    assert [p["cl"] for p in points] == pytest.approx(LIFTS)
    for key in ("alpha", "refined_alpha"):
        assert [p[key] for p in points] == pytest.approx([-1, -0.5, 0, 0.5, 1])
    for key in ("cm", "refined_cm"):
        assert [p[key] for p in points] == pytest.approx([-0.08] * 5)
    assert points[-1]["cd"] == pytest.approx(0.009)
    assert points[-1]["refined_cd"] == pytest.approx(0.01155)
    assert {"CST 638", winner["name"]} <= sweeps.keys()
    assert all(sorted(panels) == [200, 240] for panels in sweeps.values())
    best = tmp_path / "best.dat"
    name = best.read_text().splitlines()[0]
    assert name == winner["name"]
    for design in sweeps:
        assert sorted(screens[design]) == pytest.approx(LIFTS)
    regenerated = tmp_path / "regenerated.dat"
    CSTDesign(name, **winner["cst"]).geometry().export_dat(regenerated)
    assert best.read_bytes() == regenerated.read_bytes()
    paired = pd.read_csv(tmp_path / "points.csv")
    assert paired.cl.tolist() == pytest.approx(LIFTS)
    assert paired.worst_ratio.tolist() == pytest.approx([0.9, 0.9, 0.9, 0.9, 1.05])
    assert paired.refined_reduction_pct.iloc[-1] == pytest.approx(-5)
    for filename in ("history.csv", "summary.md", "comparison.png"):
        assert (tmp_path / filename).stat().st_size > 0


def test_multipoint_improves_both_sweeps_at_every_lift(tmp_path):
    winner, _, _ = run_case(tmp_path, "better")
    assert winner["score"] == pytest.approx(0.9)
    assert winner["all_points_improved"] is True


def test_multipoint_retains_reference_only_after_valid_comparison(tmp_path):
    winner, _, sweeps = run_case(tmp_path, "worse")
    assert len(sweeps) > 1
    assert winner["name"] == "CST 638" and winner["score"] == pytest.approx(1)
    assert (tmp_path / "best.dat").read_bytes() == (tmp_path / "baseline.dat").read_bytes()


@pytest.mark.parametrize("failure", ["screen", "gap", "moment", "reference"])
def test_one_missing_or_infeasible_off_center_point_blocks_selection(tmp_path, failure):
    winner, screens, sweeps = run_case(tmp_path, failure)
    if failure == "screen":
        assert len(screens) > 1
    elif failure == "reference":
        assert 240 in sweeps["CST 638"]
    else:
        assert len(sweeps) > 1
    assert winner is None
    assert not (tmp_path / "best.dat").exists()
