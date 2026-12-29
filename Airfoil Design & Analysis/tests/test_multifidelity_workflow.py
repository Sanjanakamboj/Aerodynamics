"""Check the full case matrix, result provenance and exported section."""

import json
from itertools import product

import numpy as np
import pandas as pd
import pytest

from cfd import LIFTS, REYNOLDS
from multifidelity import DESIGNS
from multifidelity import __main__ as workflow
from optimization.refine import RC596, REFINE_SEED, build_refinement


def _inputs(tmp_path, monkeypatch):
    def select(out):
        rows = [
            {
                "design": d,
                "reynolds": re,
                "cl": cl,
                "cd": 0.012,
                "cm": -0.08,
                "alpha": 1.5,
            }
            for d, re, cl in product(DESIGNS, REYNOLDS, LIFTS)
        ]
        pd.DataFrame(rows).to_csv(out / "xfoil.csv", index=False)
        return {
            "RC596": RC596,
            "MF1": build_refinement(REFINE_SEED, [0.121, *np.zeros(11)], "MF1"),
            "MF2": build_refinement(REFINE_SEED, [0.122, *np.zeros(11)], "MF2"),
        }

    def mesh(path, scale, design):
        path.write_text(f"{design.name} {scale}")
        return {"scale": scale}

    monkeypatch.setattr("multifidelity.screen.select", select)
    monkeypatch.setattr("cfd.mesh.build_mesh", mesh)
    workflow.prepare(tmp_path)


def test_batch_matrix_and_selection(tmp_path, monkeypatch):
    _inputs(tmp_path, monkeypatch)

    def solve(folder, mesh, re, alpha, model, *, timeout):
        assert timeout == 4200
        assert model == "lm"
        assert mesh.name.startswith(folder.name + "-")
        # Deliberately let the runner-up in XFOIL win with the CFD results.
        return {
            "cl": 0.25 + 0.1 * alpha,
            "cd": {"RC596": 0.012, "MF1": 0.013, "MF2": 0.011}[folder.name],
            "cm": -0.06,
            "converged": True,
            "reason": "",
            "iterations": 1000,
            "yplus_max": 0.6,
        }

    monkeypatch.setattr(workflow, "solve", solve)
    assert len(workflow.BATCHES) == 32
    for batch in workflow.BATCHES:
        workflow.run_batch(tmp_path, batch)
    workflow.finish(tmp_path)
    assert (tmp_path / "best.dat").read_bytes() == (tmp_path / "MF2.dat").read_bytes()
    assert json.loads((tmp_path / "best_cst.json").read_text())["design"] == "MF2"
    assert len(pd.read_csv(tmp_path / "polars.csv")) == 96
    assert len(pd.read_csv(tmp_path / "matched.csv")) == 60

    case = tmp_path / "cases" / "standard-200000-a3" / "MF1" / "result.json"
    record = json.loads(case.read_text())
    workflow.write_json(case, {**record, "design": "MF2"})
    with pytest.raises(ValueError, match="Wrong result"):
        workflow.collect(tmp_path)
    case.unlink()
    rows = workflow.collect(tmp_path)
    assert len(rows) == 96 and rows.reason.eq("missing result").sum() == 1


@pytest.mark.parametrize(
    "name", ["RC596.dat", "MF2-fine.su2", "MF1-standard.su2", "xfoil.csv"]
)
def test_changed_inputs_fail_closed(tmp_path, monkeypatch, name):
    _inputs(tmp_path, monkeypatch)
    (tmp_path / name).write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed"):
        workflow.collect(tmp_path)
