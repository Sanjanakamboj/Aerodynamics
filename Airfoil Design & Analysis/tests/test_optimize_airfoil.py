import json
import shutil
from pathlib import Path
from subprocess import TimeoutExpired

import numpy as np
import pandas as pd
import pytest

from aerodynamic_analysis.xfoil_runner import XFOIL_BIN, PolarRequest, run_polar
from geometry_generator.naca4 import generate_naca4, generate_parametric
from optimization.search import (
    OptimizationConfig,
    default_grid_candidates,
    evaluate_polar,
    run_optimization,
)


def test_parametric_preserves_naca_geometry_and_export(tmp_path):
    original = generate_naca4("2412")
    parametric = generate_parametric(0.02, 0.40, 0.12, name="NACA 2412")
    for field in ("xu", "yu", "xl", "yl"):
        np.testing.assert_allclose(getattr(parametric, field), getattr(original, field))
    symmetric = generate_parametric(0, 0, 0.12, name="NACA 0012")
    np.testing.assert_allclose(symmetric.yu, -symmetric.yl)
    path = tmp_path / "2412.dat"
    parametric.export_dat(path)
    lines = path.read_text().splitlines()
    assert lines[0] == "NACA 2412"
    assert len(lines) == 2 * len(original.xu)


def test_grid_unique_shapes_and_integer_thickness_bounds():
    shapes = {(m, p, t) for m, p, t, _ in default_grid_candidates()}
    assert len(shapes) == len(default_grid_candidates()) == 51
    assert (0.02, 0.4, 0.12) in shapes
    assert {(p, t) for m, p, t in shapes if m == 0} == {(0, t) for t in (0.12, 0.13, 0.14)}
    assert {t for _, _, t, _ in default_grid_candidates(0.121, 0.139)} == {0.13}


@pytest.mark.parametrize(
    "params",
    [
        {"mode": "unknown"},
        {"reynolds": 0},
        {"mach": float("nan")},
        {"target_cl": float("inf")},
        {"t_min": 0.15, "t_max": 0.12},
        {"baseline": "abcd"},
    ],
)
def test_invalid_config(params):
    with pytest.raises(ValueError):
        OptimizationConfig(**params).validate()


def polar():
    return pd.DataFrame(
        {
            "alpha": [1.0, 1.5, 2.0],
            "CL": [0.4, 0.6, 0.75],
            "CD": [0.006, 0.010, 0.014],
            "CM": [-0.04, -0.08, -0.09],
        }
    )


def test_exact_and_interpolated_operating_point():
    exact = evaluate_polar(polar(), 0.6, 0.1, 0.5)
    assert exact.feasible and exact.exact and exact.cd == pytest.approx(0.010)
    point = evaluate_polar(polar(), 0.5, 0.1, 0.5)
    assert point.feasible and not point.exact
    assert (point.alpha, point.cd, point.cm) == pytest.approx((1.25, 0.008, -0.06))


def test_exact_point_can_use_the_next_rising_pair_after_gap():
    data = polar().assign(alpha=[0.0, 1.5, 2.0])
    assert evaluate_polar(data, 0.6, 0.1, 0.5).exact
    assert evaluate_polar(data, 0.5, 0.1, 0.5).reason == "alpha_gap"


def test_empty_grid_only_allowed_for_continuous_search():
    with pytest.raises(ValueError, match="whole percentage"):
        OptimizationConfig(t_min=0.121, t_max=0.129).validate()
    OptimizationConfig(mode="de", t_min=0.121, t_max=0.129).validate()


@pytest.mark.parametrize(
    "changes",
    [
        {"alpha": [1.0, 2.0, 2.5]},  # missing angle inside bracket
        {"CL": [0.55, 0.70, 0.42]},  # only crosses target after stall
        {"CD": [0.006, 0, 0.014]},
        {"CD": [0.006, np.nan, 0.014]},
        {"CM": [-0.15, -0.15, -0.15]},
        {"CM": [0.15, 0.15, 0.15]},
    ],
)
def test_reject_unusable_operating_points(changes):
    result = evaluate_polar(polar().assign(**changes), 0.49, 0.1, 0.5)
    assert not result.feasible and result.reason


def synthetic_polar(req, timeout=20):
    # Corresponding upper and lower points share the same mean-line station.
    y = np.loadtxt(req.airfoil, skiprows=1, usecols=1)
    mid = len(y) // 2
    upper, lower = y[mid::-1], y[mid:]
    m = np.max((upper + lower) / 2)
    t = np.max(upper - lower)
    alpha = np.arange(req.alpha_start, req.alpha_end + 1e-9, req.alpha_step)
    cl = 0.1 * alpha + 10 * m
    cd = 0.006 + (m - 0.02) ** 2 + (t - 0.12) ** 2 + 0.01 * (cl - 0.49) ** 2
    return pd.DataFrame({"alpha": alpha, "CL": cl, "CD": cd, "CM": -2 * m})


def test_seeded_search_verifies_finalists_and_recovers_from_timeout(tmp_path):
    cfg = OptimizationConfig(mode="both", de_maxiter=1, seed=17)
    histories = []
    for directory in (tmp_path / "first", tmp_path / "repeat"):
        calls = []

        def runner(req, timeout=20, calls=calls):
            calls.append((req.alpha_step, req.n_panels))
            if len(calls) == 3:
                raise TimeoutExpired("xfoil", timeout)
            return synthetic_polar(req)

        result = run_optimization(cfg, directory, polar_runner=runner)
        assert result["counts"]["errors"] == 1
        assert result["baseline"]["feasible"] and result["winner"]["feasible"]
        assert abs(result["winner"]["cm"]) <= cfg.max_abs_cm
        assert {(0.5, 160), (0.25, 200)} <= set(calls)
        history = pd.read_csv(directory / "history.csv")
        assert {"grid", "de", "verify", "verify_baseline"} <= set(history.stage)
        verified = history[(history.stage == "verify") & history.feasible]
        assert result["winner"]["cd"] == pytest.approx(verified.cd.min())
        histories.append(history[["stage", "m", "p", "t", "cd", "feasible"]])
        for file in ("baseline.dat", "best.dat", "comparison.png", "summary.md"):
            assert (directory / file).stat().st_size > 0
        saved = json.loads((directory / "summary.json").read_text())
        assert saved["winner"]["name"] == result["winner"]["name"]
    pd.testing.assert_frame_equal(*histories)


def test_out_of_bounds_baseline_cannot_win(tmp_path):
    cfg = OptimizationConfig(mode="grid", t_min=0.13, t_max=0.14)
    result = run_optimization(cfg, tmp_path, polar_runner=synthetic_polar)
    assert result["baseline"]["cd"] < result["winner"]["cd"]
    assert result["winner"]["name"] != result["baseline"]["name"]


@pytest.mark.parametrize("fail_all", [True, False])
def test_no_winner_without_verified_results(tmp_path, fail_all):
    def runner(req, timeout=20):
        if fail_all or req.alpha_step == 0.25:
            raise RuntimeError("no convergence")
        return synthetic_polar(req)

    result = run_optimization(OptimizationConfig(mode="grid"), tmp_path, polar_runner=runner)
    assert result["winner"] is None and result["counts"]["errors"] > 0
    assert not (tmp_path / "best.dat").exists()


@pytest.mark.skipif(not shutil.which(XFOIL_BIN), reason="XFOIL executable unavailable")
def test_xfoil_matches_saved_naca2412_reference(tmp_path):
    path = tmp_path / "2412.dat"
    generate_naca4("2412").export_dat(path)
    actual = run_polar(PolarRequest(str(path), reynolds=1e6, mach=0.0, alpha_end=4.0))
    reference = Path(__file__).resolve().parents[1] / "Airfoils/NACA 2412/polar_Re1000000.dat"
    expected = evaluate_polar(pd.read_csv(reference, sep=r"\s+"), 0.49, 0.1, 1.0)
    point = evaluate_polar(actual, 0.49, 0.1, 1.0)
    assert point.feasible and expected.feasible
    assert point.alpha == pytest.approx(expected.alpha, abs=0.1)
    assert point.cd == pytest.approx(expected.cd, rel=0.05)
    assert point.cm == pytest.approx(expected.cm, abs=0.005)


def test_continuous_search_retains_a_better_eligible_reference(tmp_path):
    def runner(req, timeout=20):
        name = Path(req.airfoil).read_text().splitlines()[0]
        return synthetic_polar(req).assign(CD=0.006 if name == "NACA 2412" else 0.012)

    result = run_optimization(OptimizationConfig(mode="de", de_maxiter=1), tmp_path, runner)
    assert result["winner"]["name"] == "NACA 2412"
    assert result["drag_reduction_pct"] == 0
    assert (tmp_path / "best.dat").read_bytes() == (tmp_path / "baseline.dat").read_bytes()


def test_failed_verification_allows_next_ranked_candidate(tmp_path):
    checked = []

    def runner(req, timeout=20):
        if req.n_panels == 200:
            checked.append(Path(req.airfoil).read_text().splitlines()[0])
            if 2 <= len(checked) <= 4:
                raise RuntimeError("interrupted polar")
        return synthetic_polar(req).assign(CD=0.01)

    result = run_optimization(OptimizationConfig(mode="grid"), tmp_path, runner)
    assert result["winner"]["name"] == checked[4]
    assert len(checked) == 7


def test_reuse_of_existing_result_directory_is_rejected(tmp_path):
    (tmp_path / "best.dat").write_text("previous result")
    with pytest.raises(ValueError, match="empty"):
        run_optimization(OptimizationConfig(), tmp_path, synthetic_polar)
    assert (tmp_path / "best.dat").read_text() == "previous result"
