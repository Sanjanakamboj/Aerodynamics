"""Exercise the SU2 interface independently of the installed CFD solver."""

import json
import math
from pathlib import Path

import pandas as pd
import pytest

from cfd import LIFTS, REYNOLDS
from cfd.__main__ import CASES, SCALES, collect, digest, run_case, summarize
from cfd.solver import assess, configuration, solve, wall_resolution


def test_incompressible_configuration():
    config = configuration(150000, 3)
    assert "SOLVER= INC_RANS" in config
    assert "KIND_TRANS_MODEL" not in config
    assert "KIND_TRANS_MODEL= LM" in configuration(200000, 0, model="lm")
    values = dict(line.split("= ", 1) for line in config.splitlines() if line)
    ux, uy, _ = map(float, values["INC_VELOCITY_INIT"].strip("()").split(","))
    assert math.degrees(math.atan2(uy, ux)) == pytest.approx(3)
    assert math.hypot(ux, uy) / float(values["MU_CONSTANT"]) == pytest.approx(150000)
    with pytest.raises(ValueError):
        configuration(0, 3)


def fake_output(path, *, reached=True, cd="0.012", rms=-7, jump=0.0):
    (path / "run.log").write_text(
        "| Reynolds Number|   -|   -|    -|   200000|\n"
        + ("All convergence criteria satisfied.\n" if reached else "")
        + "Exit Success (SU2_CFD)\n"
    )
    (path / "history.csv").write_text(
        '"Inner_Iter",    "rms[P]"   , "rms[U]", "rms[V]", "CL", "CD", "CMz"\n'
        + "".join(
            f"{i}, -7, {rms}, -7, {0.42 + (jump if i == 50 else 0)}, {cd}, 0.07\n"
            for i in range(100)
        )
    )
    (path / "surface.vtk").write_text(
        "POINT_DATA 3\nSCALARS Y_Plus double 1\nLOOKUP_TABLE default\n0.2 0.8 0.1\n"
        "SCALARS Eddy_Viscosity double 1\nLOOKUP_TABLE default\n1 1 1\n"
    )


def test_reports_nose_up_moment_and_checks_reynolds(tmp_path):
    fake_output(tmp_path)
    result = assess(tmp_path, 200000)
    assert result["converged"] and result["iterations"] == 100
    assert result["cm"] == -0.07 and result["yplus_max"] == 0.8
    with pytest.raises(ValueError, match="Reynolds"):
        assess(tmp_path, 150000)
    with pytest.raises(ValueError, match="wall"):
        (tmp_path / "bad.vtk").write_text(
            "POINT_DATA 2\nSCALARS Y_Plus double 1\nLOOKUP_TABLE default\n0.2"
        )
        wall_resolution(tmp_path / "bad.vtk")


@pytest.mark.parametrize("change", [{"reached": False}, {"jump": 0.004}, {"rms": -5}])
def test_rejects_unsettled_case(tmp_path, change):
    fake_output(tmp_path, **change)
    result = assess(tmp_path, 200000)
    assert not result["converged"] and result["reason"]


@pytest.mark.parametrize("bad", ["NaN", "inf", "-0.1"])
def test_rejects_invalid_drag(tmp_path, bad):
    fake_output(tmp_path, cd=bad)
    with pytest.raises(ValueError, match="Nonphysical"):
        assess(tmp_path, 200000)


@pytest.mark.parametrize("settles", [True, False])
def test_retry_changes_only_cfl_and_keeps_unsettled_results(
    tmp_path, monkeypatch, settles
):
    path = tmp_path / "case"
    path.mkdir()
    mesh = tmp_path / "grid.su2"
    mesh.write_text("shared mesh")

    def run(cmd, *, cwd, **kwargs):
        fake_output(cwd, reached=settles and (cwd / "first_attempt").exists())
        (cwd / "surface.csv").touch()

    monkeypatch.setattr("cfd.solver.subprocess.run", run)
    data = solve(path, mesh, 200000, 3, "sst")
    assert data["attempts"] == 2 and data["first_reason"] == "iteration limit"
    assert data["converged"] == settles
    initial = path / "first_attempt"
    assert not assess(initial, 200000)["converged"]
    assert "5.0, 25," in (initial / "case.cfg").read_text()
    assert (initial / "case.cfg").read_text().replace("5.0, 25,", "5.0, 12,") == (
        path / "case.cfg"
    ).read_text()


def test_assemble_cases_and_keep_missing_angles(tmp_path, monkeypatch):
    meshes = {}
    for name in SCALES:
        path = tmp_path / f"{name}.su2"
        path.write_text(name)
        meshes[name] = {"sha256": digest(path)}
    (tmp_path / "plan.json").write_text(json.dumps({"cases": CASES, "meshes": meshes}))
    pd.DataFrame(
        [
            {"reynolds": re, "cl": cl, "cd": 0.01, "alpha": 1, "cm": -0.08}
            for re in REYNOLDS
            for cl in LIFTS
        ]
    ).to_csv(tmp_path / "xfoil.csv", index=False)

    def fake_run(cmd, *, cwd, **kwargs):
        assert (Path(cwd) / cmd[1]).is_file()
        assert (Path(cwd) / "mesh.su2").exists()
        fake_output(cwd)

    monkeypatch.setattr("cfd.solver.subprocess.run", fake_run)
    for name, case in CASES.items():
        # Inject a known polar to isolate the aggregation logic.
        monkeypatch.setattr(
            "cfd.solver.assess",
            lambda path, re, case=case: {
                "cl": 0.28 + 0.1 * case["alpha"],
                "cd": 0.012,
                "cm": -0.05,
                "yplus_max": 0.6,
                "iterations": 1000,
                "converged": True,
                "reason": "",
            },
        )
        run_case(tmp_path, name)
    summarize(tmp_path)
    result = pd.read_csv(tmp_path / "matched.csv")
    assert len(result) == 35 and result.status.eq("ok").all()
    assert result.delta_cd_pct.to_numpy() == pytest.approx(20)
    (tmp_path / "cases/sst-standard-200000-a2/result.json").unlink()
    rows = collect(tmp_path)
    assert len(rows) == len(CASES) and rows.converged.sum() == len(CASES) - 1
    with pytest.raises(SystemExit, match="Incomplete"):
        summarize(tmp_path)
    result = pd.read_csv(tmp_path / "matched.csv")
    subset = result.query(
        "cl == 0.49 and reynolds == 200000 and mesh == 'standard' and model == 'sst'"
    )
    assert subset.status.item() == "unbracketed_cl"
    (tmp_path / "standard.su2").write_text("changed")
    with pytest.raises(ValueError, match="mesh"):
        collect(tmp_path)
