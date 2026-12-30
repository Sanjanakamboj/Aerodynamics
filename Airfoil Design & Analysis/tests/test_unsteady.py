"""Regression checks for the physical setup and conversion of SU2 velocity fields."""

import numpy as np
import pytest

from unsteady import (
    ANGLES,
    DT,
    RE,
    STALL_ANGLES,
    START,
    STEPS,
    STRIDE,
    SUPPORTED_ANGLES,
)
from unsteady.fields import _geometry, _parts, _weights, sample, vorticity
from unsteady.solver import build_config, copy_mesh, prepare_mesh, rotation, section


@pytest.mark.parametrize("angle", SUPPORTED_ANGLES)
def test_unsteady_config(angle):
    lines = build_config(angle).splitlines()
    cfg = dict(line.split("= ", 1) for line in lines)
    assert len(cfg) == len(lines)
    assert cfg["TIME_DOMAIN"] == "YES"
    assert cfg["TIME_MARCHING"] == "DUAL_TIME_STEPPING-2ND_ORDER"
    assert float(cfg["MAX_TIME"]) > float(cfg["TIME_STEP"]) * int(cfg["TIME_ITER"])
    assert float(cfg["MU_CONSTANT"]) == 1 / RE
    assert "ITER" not in cfg and "CONV_CAUCHY_EPS" not in cfg
    assert cfg["KIND_TURB_MODEL"] == "SST"
    assert "SOLUTION" in cfg["VOLUME_OUTPUT"]
    assert cfg["OUTPUT_FILES"] == "(PARAVIEW_ASCII)"
    assert int(cfg["OUTPUT_WRT_FREQ"]) == STRIDE
    ux, uy, _ = map(float, cfg["INC_VELOCITY_INIT"].strip("()").split(","))
    np.testing.assert_allclose([ux, uy] @ rotation(angle), [1, 0], atol=1e-12)
    body = section(angle)
    assert body[:, 0].max() <= 1.01 and body[:, 1].min() > -0.6
    assert len(range(START, STEPS, STRIDE)) == 600
    assert DT * (STEPS - START) == 24


def test_limits_and_missing_snapshot(tmp_path):
    with pytest.raises(ValueError):
        build_config(5)
    with pytest.raises(FileNotFoundError):
        sample(tmp_path, [0], 20, tmp_path)


def test_tri_quad_rotation(tmp_path):
    p = tmp_path / "field_00000.vtk"
    vtk = """# vtk DataFile Version 3.0
rot
ASCII
DATASET UNSTRUCTURED_GRID
POINTS 5 float
0 0 0
1 0 0
1 1 0
0 1 0
2 0.5 0
CELLS 2 9
4 0 1 2 3
3 1 4 2
CELL_TYPES 2
9 5
POINT_DATA 5
VECTORS Velocity float
0 0 0
0 1 0
-1 1 0
-1 0 0
-0.5 2 0
"""
    p.write_text(vtk)
    grid, velocity = _parts(p)
    xy, tri = _geometry(grid)
    assert tri.shape == (3, 3)
    x = y = np.linspace(0.1, 0.9, 10)
    targets = np.stack(np.meshgrid(x, y), axis=-1).reshape(-1, 2)
    w, mask = _weights(xy, tri, np.vstack([targets, [3, 0]]))
    assert mask[-1] and not mask[:-1].any()
    u, v = (w @ velocity)[:-1].reshape(10, 10, 2).transpose(2, 0, 1)
    np.testing.assert_allclose(vorticity(u, v, x, y), 2, atol=1e-10)
    p.write_text(vtk.replace("Velocity", "Omega"))
    with pytest.raises(ValueError, match="velocity"):
        _parts(p)


def test_wake_mesh(tmp_path):
    pytest.importorskip("gmsh")
    import shutil

    grid = tmp_path / "grid"
    prepare_mesh(grid)
    shutil.copyfile(grid / "RC596.dat", tmp_path / "RC596.dat")
    stats = copy_mesh(grid, tmp_path)
    (grid / "mesh.su2").write_text("tampered")
    with pytest.raises(ValueError, match="Inconsistent"):
        copy_mesh(grid, tmp_path)
    assert stats["min_quality"] > 0
    assert stats["triangles"] > 30000 and stats["quads"] > 5000


@pytest.mark.parametrize("angles", [ANGLES, STALL_ANGLES])
def test_comparison_requires_all_verified_sections(tmp_path, angles):
    import json

    import pandas as pd

    from cfd import digest
    from unsteady.__main__ import summary

    for angle in angles:
        directory = tmp_path / f"a{angle}"
        directory.mkdir()
        for name in ("RC596.dat", "mesh.su2", "wake.mp4"):
            (directory / name).write_bytes(b"fixture")
        metrics = {
            "angle": angle,
            "reynolds": RE,
            "dt": DT,
            "steps": STEPS,
            "frames": 600,
            "discarded": START,
            "stride": STRIDE,
            "geometry_sha256": digest(directory / "RC596.dat"),
            "mesh_sha256": digest(directory / "mesh.su2"),
            "cl_mean": 0.5,
            "cd_mean": 0.05,
            "cl_std": 0.001,
            "dominant_st": None,
            "fraction_meeting_target": 1.0,
            "diagnosis": "Inconclusive",
        }
        (directory / "metrics.json").write_text(json.dumps(metrics))
    summary(tmp_path, angles)
    assert list(pd.read_csv(tmp_path / "comparison.csv").angle) == list(angles)
    report = (tmp_path / "summary.md").read_text()
    assert ("stall angle unresolved" in report) == (angles == STALL_ANGLES)
    (tmp_path / f"a{angles[1]}" / "mesh.su2").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Inconsistent"):
        summary(tmp_path, angles)


def test_sweep_plan(monkeypatch, capsys):
    import json

    from unsteady.__main__ import main

    for args, expected in [
        ([], [4, 8, 12, 16, 20]),
        (["--sweep", "stall"], list(range(12, 21))),
    ]:
        monkeypatch.setattr("sys.argv", ["unsteady", "--plan", *args])
        main()
        assert json.loads(capsys.readouterr().out) == expected

    for args in [
        ["--angle", "13"],
        ["--sweep", "stall", "--angle", "8"],
        ["--sweep", "other", "--plan"],
    ]:
        monkeypatch.setattr("sys.argv", ["unsteady", *args])
        with pytest.raises(SystemExit, match="2"):
            main()


def test_separate_lift_turnover_and_wake_onset():
    from unsteady.analysis import UNRELIABLE, onset_report

    rows = [
        {
            "angle": a,
            "cl_mean": 1.4 - 0.03 * abs(a - 14),
            "dominant_st": 0.5 if a >= 18 else None,
            "diagnosis": "ok",
        }
        for a in STALL_ANGLES
    ]
    lift, wake = onset_report(rows)
    assert "14°" in lift and "falls to" in lift and "15°" in lift
    assert "first shared persistent peak occurs at 18°" in wake and "17°" in wake
    rows[0]["dominant_st"] = 0.33
    rows[0]["cl_mean"] = 1.6
    lift, wake = onset_report(rows)
    assert "unresolved" in lift and "already present" in wake
    with pytest.raises(ValueError):
        onset_report(rows[1:])
    rows[4]["diagnosis"] = UNRELIABLE
    assert "withheld" in onset_report(rows)[0]
    rows[5]["cl_mean"] = np.nan
    with pytest.raises(ValueError):
        onset_report(rows)
