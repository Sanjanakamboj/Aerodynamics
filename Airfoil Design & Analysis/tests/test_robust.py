"""Robust CST configuration and scoring across matched operating conditions."""

import numpy as np
import pytest

import optimize_airfoil as cli
from optimization import multipoint
from optimization.search import OptimizationConfig, reynolds_grid


def test_robust_grid_and_rounding():
    assert reynolds_grid(200_000) == (150_000, 200_000, 250_000)
    assert reynolds_grid(160_001) == (120_001, 160_001, 200_001)
    assert reynolds_grid(8_000_000)[-1] == 10_000_000


@pytest.mark.parametrize("center", [10_000, 8_000_001, 120000.0, True, float("inf")])
def test_robust_config_rejects_invalid_reynolds_range(center):
    with pytest.raises(ValueError):
        OptimizationConfig(mode="robust", baseline="MP1227", reynolds=center).validate()


@pytest.mark.parametrize("baseline", ["2412", "MP1227"])
def test_robust_cli(tmp_path, monkeypatch, baseline):
    def run(cfg, out, runner):
        assert cfg == OptimizationConfig(mode="robust", baseline="MP1227", de_maxiter=40)
        assert callable(runner)
        (out / "summary.md").write_text("Robust")
        return {"winner": {"name": "RC 2"}}

    monkeypatch.setattr(cli.shutil, "which", lambda _: "xfoil")
    monkeypatch.setattr(multipoint, "run_multipoint_optimization", run)
    assert (
        cli.main(
            [
                "--mode=robust",
                f"--baseline={baseline}",
                "--de-maxiter=40",
                f"--output-dir={tmp_path}",
            ]
        )
        == 0
    )


def test_robust_cli_rejects_wrong_reference():
    with pytest.raises(SystemExit) as error:
        cli.main(["--mode=robust", "--baseline=CST638"])
    assert error.value.code == 2


def test_robust_score_rejects_partial_grids():
    valid = np.full((2, 3, 5), 0.01)
    partial = valid.copy()
    partial[1, 2, 0] = np.nan
    negative = valid.copy()
    negative[0, 0, 1] = -0.001
    for bad in (partial, negative, valid[:1], valid[:, :2], valid[:, :, :4], valid[:, 0], []):
        with pytest.raises(ValueError):
            multipoint.score_multipoint(bad, bad, robust=True, verify=True)
        with pytest.raises(ValueError):
            multipoint.score_multipoint(valid, bad, robust=True, verify=True)


def test_single_bad_condition_can_outweigh_lower_mean_drag():
    ref = np.full((2, 3, 5), 0.01)
    balanced = ref * 0.95
    uneven = ref * 0.92
    uneven[1, 2, 4] = 0.011
    first = multipoint.score_multipoint(balanced, ref, robust=True, verify=True)
    second = multipoint.score_multipoint(uneven, ref, robust=True, verify=True)
    assert first["all_points_improved"] and not second["all_points_improved"]
    assert second["worst_ratio"] == pytest.approx(1.10)
    assert first["mean_ratio"] > second["mean_ratio"]
    assert first["score"] < second["score"]
