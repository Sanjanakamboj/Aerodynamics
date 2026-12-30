"""Check LM activation, independent residual diagnostics and saved node data."""

import numpy as np
import pandas as pd
import pytest

from unsteady.transition import LM_LOG, validate_lm


@pytest.fixture
def case(tmp_path):
    (tmp_path / "run.log").write_text(LM_LOG)
    vtk = """# vtk DataFile Version 3.0
SU2
ASCII
DATASET UNSTRUCTURED_GRID
POINTS 3 double
0 0 0 1 0 0 0 1 0
CELLS 1 4
3 0 1 2
CELL_TYPES 1
5
POINT_DATA 3
SCALARS LM_gamma double 1
LOOKUP_TABLE default
0.1 0.2 0.8
SCALARS LM_Re_t double 1
LOOKUP_TABLE default
20 30 40
SCALARS LM_gamma_eff double 1
LOOKUP_TABLE default
0.1 1.6 0.8
"""
    for k in (2, 6, 8):
        (tmp_path / f"field_{k:05d}.vtk").write_text(vtk)
    return pd.DataFrame({"rms[LM_1]": [-3, -2], "rms[LM_2]": [-0.5, -1]})


def test_lm_nodal_snapshots(tmp_path, case):
    stats = validate_lm(tmp_path, tmp_path, [2, 4, 6, 8], case)
    assert stats == {
        "lm_snapshots": 3,
        "lm_1_max_log_rms": -2,
        "lm_2_max_log_rms": -0.5,
    }
    for k in (2, 6, 8):
        with np.load(tmp_path / f"transition_{k:05d}.npz") as data:
            np.testing.assert_array_equal(data["xy"], [[0, 0], [1, 0], [0, 1]])
            np.testing.assert_array_equal(data["LM_gamma"], [0.1, 0.2, 0.8])
            np.testing.assert_array_equal(data["LM_Re_t"], [20, 30, 40])
            np.testing.assert_array_equal(data["LM_gamma_eff"], [0.1, 1.6, 0.8])


@pytest.mark.parametrize(
    "old,new",
    [
        ("POINT_DATA 3", "POINT_DATA 4"),
        ("0.1 0.2 0.8", "0.1 0.1 0.1"),
        ("LM_gamma_eff", "other"),
        ("20 30 40", "20 nan 40"),
        ("20 30 40", "20 30"),
        ("0 1 0", "0 2 0"),
    ],
)
def test_lm_rejects_corrupt_snapshot(tmp_path, case, old, new):
    path = tmp_path / "field_00006.vtk"
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(ValueError):
        validate_lm(tmp_path, tmp_path, [2, 4, 6, 8], case)
    assert not list(tmp_path.glob("transition_*.npz"))


def test_lm_requires_activation_and_history(tmp_path, case):
    with pytest.raises(ValueError, match="ordered"):
        validate_lm(tmp_path, tmp_path, [2, 8], case)
    with pytest.raises(ValueError, match="residuals"):
        validate_lm(tmp_path, tmp_path, [2, 6, 8], case.iloc[:, :1])
    with pytest.raises(ValueError, match="residuals"):
        validate_lm(tmp_path, tmp_path, [2, 6, 8], case * np.nan)
    (tmp_path / "run.log").write_text("Exit Success (SU2_CFD)")
    with pytest.raises(ValueError, match="activation"):
        validate_lm(tmp_path, tmp_path, [2, 6, 8], case)
