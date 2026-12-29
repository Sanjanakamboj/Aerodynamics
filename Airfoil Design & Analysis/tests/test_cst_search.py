"""Exercise the complete CST search without an XFOIL installation."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from geometry_generator.cst import CSTDesign
from optimization.search import OptimizationConfig, run_optimization

# GitHub run 52540455321, best.dat (DE 216).
REFERENCE_SHA256 = "0380be964aec71b39fb220f195d8af059fc157c85039c64e28e904ef870128b9"


def run_case(out, *, candidate_cd=0.009, failure=None):
    cfg = OptimizationConfig(mode="cst", baseline="DE216", de_maxiter=1)
    checked = {160: [], 200: [], 240: []}

    def runner(req, timeout=20, *, target_cl=None):
        name, coordinates = Path(req.airfoil).read_text().split("\n", 1)
        candidate = name.startswith("CST")
        assert candidate or name == "DE 216"
        if candidate:
            checked[req.n_panels].append(coordinates)
        if failure == "all":
            raise RuntimeError("XFOIL failed")
        if target_cl is not None:
            assert req.n_panels == 160 and target_cl == cfg.target_cl
            # Screening always predicts an improvement, even for poor finalists.
            cd = 0.0089 if candidate else 0.010
            return pd.DataFrame({"alpha": [0.1], "CL": [target_cl], "CD": [cd], "CM": [-0.08]})

        assert (req.alpha_start, req.alpha_end) == (-4, 9)
        assert (req.n_panels, req.alpha_step) in {(200, 0.25), (240, 0.1)}
        if candidate and failure == "primary" and req.n_panels == 200:
            raise RuntimeError("No converged polar")
        alpha = np.arange(req.alpha_start, req.alpha_end + 1e-8, req.alpha_step)
        cd = candidate_cd if candidate else 0.010
        bad_moment = candidate and failure == "secondary" and req.n_panels == 240
        return pd.DataFrame(
            {
                "alpha": alpha,
                "CL": 0.48 + 0.1 * alpha,
                "CD": cd,
                "CM": -0.12 if bad_moment else -0.08,
            }
        )

    result = run_optimization(cfg, out, polar_runner=runner)
    saved = json.loads((out / "summary.json").read_text())
    assert saved["winner"] == result["winner"]
    assert saved["baseline"]["name"] == "DE 216"
    assert hashlib.sha256((out / "baseline.dat").read_bytes()).hexdigest() == REFERENCE_SHA256
    assert checked[160]
    return saved, checked


def test_cst_winner_reproduces_verified_geometry_and_seed(tmp_path):
    first, calls = run_case(tmp_path / "first")
    repeat, repeated_calls = run_case(tmp_path / "repeat")
    assert calls[160] == repeated_calls[160]
    winner = first["winner"]
    assert winner == repeat["winner"] and winner in first["verified_finalists"]
    assert first["evolution"]["generations"] == 1
    assert first["drag_reduction_pct"] == pytest.approx(10.0)
    assert winner["name"].startswith("CST") and winner["cd"] == pytest.approx(0.009)

    best = tmp_path / "first" / "best.dat"
    name, coordinates = best.read_text().split("\n", 1)
    assert name == winner["name"]
    assert all(coordinates in calls[panels] for panels in (160, 200, 240))
    params = winner["cst"]
    shape = CSTDesign(
        name,
        np.asarray(params["au"]),
        np.asarray(params["al"]),
        te_mid=params["te_mid"],
        te_gap=params["te_gap"],
        le_weight=params["le_weight"],
        n_pts=(len(coordinates.splitlines()) + 1) // 2,
    )
    regenerated = tmp_path / "regenerated.dat"
    shape.geometry().export_dat(regenerated)
    assert regenerated.read_bytes() == best.read_bytes()


def test_cst_retains_better_reference_after_verification(tmp_path):
    result, calls = run_case(tmp_path, candidate_cd=0.011)
    assert calls[200] and calls[240]
    assert result["winner"]["name"] == "DE 216"
    assert result["drag_reduction_pct"] == 0
    assert (tmp_path / "best.dat").read_bytes() == (tmp_path / "baseline.dat").read_bytes()


@pytest.mark.parametrize("failure", ["all", "primary", "secondary"])
def test_cst_cannot_win_on_screening_alone(tmp_path, failure):
    result, calls = run_case(tmp_path, failure=failure)
    if failure != "all":
        assert result["baseline"]["feasible"] and calls[200]
    if failure == "secondary":
        assert calls[240]
    assert result["winner"] is None and result["drag_reduction_pct"] is None
    assert not (tmp_path / "best.dat").exists()
    history = pd.read_csv(tmp_path / "history.csv")
    rejected = history[~history.feasible]
    assert not rejected.empty and rejected.reason.notna().all()
