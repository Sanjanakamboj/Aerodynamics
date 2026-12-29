"""Exercise seeded searches and geometry-based selection without solver binaries."""

import json
from itertools import product
from pathlib import Path

import pandas as pd
import pytest

from cfd import LIFTS, REYNOLDS
from multifidelity import screen as mf
from optimization import multipoint
from optimization.search import PolarMetrics


def test_search_preserves_refinement_history(tmp_path, monkeypatch):
    def group(design, cfg, runner, lifts):
        assert cfg.mode == "refine" and cfg.seed == 271 and cfg.max_abs_cm == 0.10
        assert cfg.reynolds in REYNOLDS and lifts == LIFTS
        return [PolarMetrics("", 1.0, 0.01, -0.08, True) for _ in lifts]

    monkeypatch.setattr(multipoint, "_screen_lifts", group)
    result = mf.screen(tmp_path, 271, 1)
    history = pd.read_csv(tmp_path / "history-271.csv")
    assert result["population"] == 32
    assert len(history) == 64 and history.generation.tolist() == [0] * 32 + [1] * 32
    assert history.params.map(lambda p: len(json.loads(p)) == 12).all()
    assert history.iloc[0].score == 1
    for re, cl in product(REYNOLDS, LIFTS):
        assert history.iloc[0][f"cd_{re}_{cl}"] == 0.01
        assert history.iloc[0][f"cm_{re}_{cl}"] == -0.08


def _histories(out):
    # Only vary leading-edge camber. Each 0.01 offset gives RMS ≈ 0.000284.
    for seed, offsets in zip(
        mf.SEEDS, [[0, 0.01], [0.02, 0.021], [0.03, -0.02], [-0.03, -0.04]], strict=True
    ):
        rows = []
        for i, offset in enumerate(offsets):
            rows.append(
                {
                    "name": f"RF {offset}",
                    "generation": 0,
                    "feasible": offset != -0.04,
                    "params": json.dumps(
                        [mf.REFINE_SEED.ref_t] + [0.0] * 10 + [offset]
                    ),
                    "score": 1.0 + i * 0.01 + seed * 1e-6,
                }
            )
        pd.DataFrame(rows).to_csv(out / f"history-{seed}.csv", index=False)


def test_independent_validation_and_separation(tmp_path, monkeypatch):
    _histories(tmp_path)
    calls = []

    def run(req, *, target_cl, timeout):
        name = Path(req.airfoil).read_text().splitlines()[0]
        assert req.n_panels == 240 and req.mach == 0.044
        calls.append((name, req.reynolds, target_cl))
        drag = {
            "RC 596": 0.010,
            "RF 0.02": 0.010,
            "RF 0.03": 0.009,
            "RF -0.02": 0.011,
            "RF -0.03": 0.008,
        }[name]
        cm = -0.1
        if (req.reynolds, target_cl) == (250000, 0.59):
            if name == "RF -0.03":
                cm = -0.1001
            if name == "RF -0.02":
                drag = 0.012
        return pd.DataFrame([{"alpha": 1.0, "CL": target_cl, "CD": drag, "CM": cm}])

    monkeypatch.setattr(mf, "run_polar", run)
    designs = mf.select(tmp_path)
    assert [d.name for d in designs.values()] == ["RC 596", "MF1", "MF2"]
    short = pd.read_csv(tmp_path / "shortlist.csv").set_index("candidate")
    assert len(short) == 4 and len(calls) == len(set(calls)) == 5 * 15
    assert short.loc["RF 0.03", "design"] == "MF1"
    assert short.loc["RF 0.02", "reason"] == "too_close_to_MF1"
    assert short.loc["RF -0.03", "reason"] == "250000/0.59 cm_limit"
    assert pd.isna(short.loc["RF -0.03", "validated_score"])
    assert short.loc["RF -0.02", "design"] == "MF2"
    assert short.loc["RF -0.02", "rms_mf1"] >= 0.00075
    assert short.loc["RF -0.02", "validated_score"] == pytest.approx(
        ((14 * 1.1 + 1.2) / 15 + 1.2) / 2
    )
    points = pd.read_csv(tmp_path / "xfoil.csv")
    assert list(points) == ["design", "reynolds", "cl", "alpha", "cd", "cm"]
    assert list(points.iloc[:, :3].itertuples(index=False, name=None)) == list(
        product(designs, REYNOLDS, LIFTS)
    )


def test_missing_solves_cannot_produce_a_pair(tmp_path, monkeypatch):
    _histories(tmp_path)

    def solve(design, cfg, runner, *, panels):
        if design is not mf.RC596 and cfg.target_cl == 0.54:
            return PolarMetrics("timeout")
        return PolarMetrics("", 1.0, 0.01, -0.08, True)

    monkeypatch.setattr(mf, "_screen_cl", solve)
    with pytest.raises(RuntimeError, match="two sufficiently distinct"):
        mf.select(tmp_path)
    assert not (tmp_path / "xfoil.csv").exists()
    assert pd.read_csv(tmp_path / "shortlist.csv").reason.str.contains("timeout").all()
    monkeypatch.setattr(mf, "_screen_cl", lambda *a, **k: PolarMetrics("solver_error"))
    with pytest.raises(RuntimeError, match="RC 596 validation failed"):
        mf.select(tmp_path)
