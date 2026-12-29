"""Check the five-point XFOIL screen independently of the optimizer."""

import shutil
from dataclasses import replace

import pandas as pd
import pytest

from aerodynamic_analysis.xfoil_runner import (
    XFOIL_BIN,
    PolarRequest,
    _build_script,
    run_polar,
)
from optimization import cst
from optimization.multipoint import MP1227
from optimization.search import OptimizationConfig

LIFTS = (0.39, 0.44, 0.49, 0.54, 0.59)
CFG = OptimizationConfig(mode="robust", baseline="MP1227")


def row(cl, cd=0.01, cm=-0.08):
    return {"alpha": 1.0, "CL": cl, "CD": cd, "CM": cm}


def test_cl_commands_share_one_polar():
    req = PolarRequest("2412", 200000)
    script = _build_script(req, "p.txt", "f.dat", target_cls=LIFTS)
    assert script.count("PACC") == 2 and "ASEQ" not in script
    assert script.endswith("CL 0.39\nCL 0.44\nCL 0.49\nCL 0.54\nCL 0.59\nPACC\n")
    for targets in [(), (0.39, float("inf")), ("0.44\nQUIT",)]:
        with pytest.raises(ValueError):
            _build_script(req, "p.txt", "f.dat", target_cls=targets)
    with pytest.raises(ValueError):
        _build_script(req, "p.txt", "f.dat", target_cl=0.49, target_cls=LIFTS)


def test_partial_screen_reorders_by_lift_and_retries_bad_rows_only(monkeypatch):
    calls = []

    def runner(req, timeout, *, target_cls=None, target_cl=None):
        assert (req.reynolds, req.n_panels, req.max_iter) == (150000, 160, 150)
        calls.append(target_cls or target_cl)
        if target_cls:
            return pd.DataFrame(
                [row(0.59, 0.011), row(0.39), row(0.54, cm=-0.12), row(0.49, cd=0.0)]
            )
        return pd.DataFrame([row(target_cl, cd=0.009)])

    monkeypatch.setattr(cst, "run_polar", runner)
    scores = cst._screen_lifts(MP1227, replace(CFG, reynolds=150000), runner, LIFTS)
    assert calls == [LIFTS, 0.44, 0.49]
    assert [s.cd for s in scores] == [0.01, 0.009, 0.009, 0.01, 0.011]
    assert scores[3].reason == "cm_limit"


def test_duplicate_and_unrequested_lifts_do_not_fill_gaps(monkeypatch):
    retries = []

    def runner(req, timeout, *, target_cls=None, target_cl=None):
        if target_cls:
            return pd.DataFrame([row(x) for x in (0.39, 0.39, 0.49, 0.53, 0.59)])
        retries.append(target_cl)
        return pd.DataFrame([row(0.49)])

    monkeypatch.setattr(cst, "run_polar", runner)
    scores = cst._screen_lifts(MP1227, CFG, runner, LIFTS)
    assert retries == [0.39, 0.44, 0.54]
    assert [s.feasible for s in scores] == [False, False, True, False, True]


def test_injected_solver_keeps_the_scalar_interface():
    calls = []

    def runner(req, timeout, *, target_cl):
        calls.append(target_cl)
        return pd.DataFrame([row(target_cl)])

    assert all(s.feasible for s in cst._screen_lifts(MP1227, CFG, runner, LIFTS))
    assert calls == list(LIFTS)
    with pytest.raises(ValueError):
        cst._screen_lifts(MP1227, CFG, runner, (*LIFTS[:4], 0.54001))


@pytest.mark.skipif(not shutil.which(XFOIL_BIN), reason="XFOIL executable unavailable")
@pytest.mark.parametrize("reynolds", [150000, 200000, 250000])
def test_grouped_screen_matches_isolated_xfoil(monkeypatch, reynolds):
    def unexpected_retry(*args):
        pytest.fail("Expected all five reference points to converge in a single process")

    cfg = replace(CFG, reynolds=reynolds)
    isolated = [cst._screen_cl(MP1227, replace(cfg, target_cl=cl), run_polar) for cl in LIFTS]
    monkeypatch.setattr(cst, "_screen_cl", unexpected_retry)
    grouped = cst._screen_lifts(MP1227, cfg, run_polar, LIFTS)
    for actual, expected in zip(grouped, isolated, strict=True):
        assert actual.feasible and expected.feasible
        assert actual.cd == pytest.approx(expected.cd, abs=1e-5)
        assert actual.cm == pytest.approx(expected.cm, abs=1e-4)
