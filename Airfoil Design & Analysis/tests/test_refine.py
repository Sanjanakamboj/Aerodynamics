"""Check the RC 596 search space, geometry reconstruction and CLI routing."""

import numpy as np
import pytest

import optimize_airfoil as cli
from optimization import multipoint
from optimization.refine import (
    RC596,
    REFINE_SEED,
    build_refinement,
    refine_search_space,
)
from optimization.search import OptimizationConfig


@pytest.mark.parametrize("lo, hi", [(0.12, 0.14), (0.13, 0.14), (0.12, 0.12)])
def test_refinement_initial_population(lo, hi):
    bounds, pop = refine_search_space(REFINE_SEED, lo, hi, np.random.default_rng(7))
    _, repeat = refine_search_space(REFINE_SEED, lo, hi, np.random.default_rng(7))
    assert bounds[-1] == (-0.04, 0.04)
    assert pop.shape == (32, 12)
    np.testing.assert_array_equal(pop, repeat)
    assert pop[0, 0] == np.clip(REFINE_SEED.ref_t, lo, hi)
    assert not pop[0, 1:].any()
    lower, upper = np.asarray(bounds).T
    assert np.all((lower <= pop) & (pop <= upper))
    if lo < hi:
        assert np.all(pop[1:, 0] > lo)
    assert REFINE_SEED.ref_t == 0.12001120099177291


def test_nose_adjustment_preserves_thickness_and_seed(tmp_path):
    p = np.r_[REFINE_SEED.ref_t, np.zeros(11)]
    original = build_refinement(REFINE_SEED, p, RC596.name).geometry()
    original.export_dat(tmp_path / "seed.dat")
    RC596.geometry().export_dat(tmp_path / "reference.dat")
    assert (tmp_path / "seed.dat").read_bytes() == (
        tmp_path / "reference.dat"
    ).read_bytes()
    p[-1] = 0.02
    changed = build_refinement(REFINE_SEED, p, "RF 2").geometry()
    assert REFINE_SEED.le_weight == RC596.le_weight
    assert changed.meta["le_weight"] == pytest.approx(RC596.le_weight + p[-1])
    assert not np.allclose(original.yu, changed.yu)
    np.testing.assert_allclose(
        original.yu - original.yl, changed.yu - changed.yl, atol=1e-14
    )
    for bad in (p[:-1], np.r_[p[:-1], np.nan]):
        with pytest.raises(ValueError):
            build_refinement(REFINE_SEED, bad, "invalid")


@pytest.mark.parametrize("baseline", ["2412", "RC596"])
def test_refinement_cli(tmp_path, monkeypatch, baseline):
    def run(cfg, out, runner):
        assert cfg == OptimizationConfig(mode="refine", baseline="RC596", de_maxiter=40)
        (out / "summary.md").write_text("Refinement")
        return {"winner": {"name": "RF 2"}}

    monkeypatch.setattr(cli.shutil, "which", lambda _: "xfoil")
    monkeypatch.setattr(multipoint, "run_multipoint_optimization", run)
    args = [
        "--mode=refine",
        f"--baseline={baseline}",
        "--de-maxiter=40",
        f"--output-dir={tmp_path}",
    ]
    assert cli.main(args) == 0


def test_refinement_rejects_wrong_baseline_or_grid():
    with pytest.raises(SystemExit):
        cli.main(["--mode=refine", "--baseline=MP1227"])
    for invalid in ({"reynolds": 10000}, {"target_cl": 0.1}, {"de_maxiter": 61}):
        with pytest.raises(ValueError):
            OptimizationConfig(mode="refine", baseline="RC596", **invalid).validate()
