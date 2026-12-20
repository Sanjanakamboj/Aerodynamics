"""Integration tests that actually invoke XFOIL. Skipped automatically if the `xfoil`
binary is not on PATH, so the rest of the test suite stays runnable anywhere.
"""

import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.geometry import load_airfoil
from uav_airfoil.parsing import parse_run
from uav_airfoil.xfoil_runner import run_polar_sweep

requires_xfoil = pytest.mark.skipif(
    shutil.which("xfoil") is None, reason="xfoil binary not found on PATH"
)


@requires_xfoil
def test_run_polar_sweep_converges_attached_flow(tmp_path):
    """A few low-alpha (well below stall) points on E387 should converge cleanly."""
    af = load_airfoil("e387")
    result = run_polar_sweep(
        af, reynolds=2.0e5, alphas=[0.0, 2.0, 4.0], work_dir=tmp_path
    )
    parsed = parse_run(result)
    assert parsed.converged_alphas == [0.0, 2.0, 4.0]
    assert parsed.missing_alphas == []
    # Cambered airfoil at alpha=0 should already show positive lift.
    row0 = parsed.data[parsed.data["alpha"] == 0.0].iloc[0]
    assert row0["CL"] > 0


@requires_xfoil
def test_run_polar_sweep_handles_repo_path_with_spaces(tmp_path):
    """Regression test: this repo's own path contains a space ('Aerospace Portfolio'),
    which previously broke XFOIL's whitespace-tokenized LOAD/PACC commands."""
    af = load_airfoil("naca2412")
    space_dir = tmp_path / "dir with spaces"
    space_dir.mkdir()
    result = run_polar_sweep(af, reynolds=2.0e5, alphas=[2.0], work_dir=space_dir)
    parsed = parse_run(result)
    assert parsed.converged_alphas == [2.0]


@requires_xfoil
def test_run_polar_sweep_records_convergence_metadata(tmp_path):
    af = load_airfoil("e387")
    result = run_polar_sweep(af, reynolds=2.0e5, alphas=[2.0], work_dir=tmp_path)
    assert result.n_alphas_requested == 1
    assert result.polar_path.exists()
