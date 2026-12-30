"""Confirm identical spatial inputs and physical sampling at all 18 settings."""

import gzip
import itertools
import subprocess

import numpy as np
import pytest

from cfd import digest
from sensitivity import ANGLES, GEOM_SHA256, MESH_SHA256, RATES, case_dir
from sensitivity import __main__ as cli


def test_matrix():
    assert ANGLES == (11.75, 12, 12.25, 12.5, 12.75, 13)
    assert RATES == (50, 75, 100)


@pytest.mark.parametrize("angle,rate", list(itertools.product(ANGLES, RATES)))
def test_archived_case(tmp_path, angle, rate):
    steps, start, dt, stride = cli.prepare_case(tmp_path, angle, rate)
    assert digest(tmp_path / "mesh.su2") == MESH_SHA256
    assert digest(tmp_path / "RC596.dat") == GEOM_SHA256
    assert len(range(start, steps, stride)) == 1200
    np.testing.assert_allclose([start * dt, steps * dt, dt * stride], [24, 72, 0.04])
    cfg = dict(
        line.split("= ", 1) for line in (tmp_path / "case.cfg").read_text().splitlines()
    )
    assert cfg["TIME_MARCHING"] == "DUAL_TIME_STEPPING-2ND_ORDER"
    assert cfg["KIND_TRANS_MODEL"] == "LM" and cfg["KIND_TURB_MODEL"] == "SST"
    assert cfg["RESTART_SOL"] == "NO"
    assert int(cfg["TIME_ITER"]) == steps and float(cfg["TIME_STEP"]) == dt
    assert int(cfg["OUTPUT_WRT_FREQ"]) == stride
    assert int(cfg["INNER_ITER"]) == 80 and float(cfg["MU_CONSTANT"]) == 5e-6


def test_mesh_mismatch_stops_before_solver(tmp_path, monkeypatch):
    f = tmp_path / "test.gz"
    f.write_bytes(gzip.compress(b"changed numbering"))
    monkeypatch.setattr(cli, "MESH", f)
    with pytest.raises(ValueError, match="mesh"):
        cli.prepare_case(tmp_path, 13, 100)


def test_cli_and_runner(tmp_path, monkeypatch):
    calls = []

    def simulate(args, **kwargs):
        assert args == ["SU2_CFD", "-t", "2", "case.cfg"]
        assert (kwargs["cwd"] / "mesh.su2").exists()
        kwargs["stdout"].write(
            "dual time stepping strategy (second order in time)\nExit Success (SU2_CFD)"
        )
        return subprocess.CompletedProcess(args, 0)

    def capture(raw, out, angle, stats, steps, start, dt, stride, *, model):
        calls.append((out, angle, steps, start, dt, stride, model))
        assert stats["mesh_sha256"] == MESH_SHA256

    monkeypatch.setenv("SU2_CFD", "SU2_CFD")
    monkeypatch.setattr(cli.subprocess, "run", simulate)
    monkeypatch.setattr(cli, "postprocess", capture)
    cli.main(["--angle", "12.00", "--rate", "75", "--out", str(tmp_path)])
    assert calls == [(tmp_path / "r75-a12", 12, 5400, 1800, 1 / 75, 3, "lm")]
    assert case_dir(tmp_path, 50, 12.50).name == "r50-a12.5"
    with pytest.raises(ValueError):
        case_dir(tmp_path, 50, 11.5)


@pytest.mark.parametrize(
    "args",
    [
        [],
        ["--angle", "12"],
        ["--summary", "--rate", "100"],
        ["--angle", "11.5", "--rate", "50"],
        ["--angle", "13.00000000000000001", "--rate", "100"],
        ["--rate", "51", "--angle", "12.25"],
    ],
)
def test_reject_invalid_combinations(args):
    with pytest.raises(SystemExit, match="2"):
        cli.main(args)
