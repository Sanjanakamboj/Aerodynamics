import numpy as np
import pytest
from scipy import linalg

from airfoil_panel import LinearVortexPanelSolver, naca4_coords
from airfoil_panel.cylinder import verify_cylinder


@pytest.mark.parametrize("gamma", [0.0, -0.5, 0.5])
def test_periodic_cylinder_convergence(gamma):
    ns = [81, 161, 321, 641]
    errors = []
    for n in ns:
        row, profile = verify_cylinder(n, alpha_deg=7.0, gamma_circ=gamma)
        assert len(profile) == n == row["rank"]
        assert row["cond"] >= 1 and np.isfinite(row["cond"])
        assert row["normal_residual"] < 1e-10
        assert row["circulation"] == pytest.approx(gamma, abs=1e-10, rel=0)
        assert row["cl_exact"] == -2 * gamma
        assert abs(row["cd_cp"]) < 1e-10
        errors.append(row["cp_rms"])
    rates = -np.diff(np.log(errors)) / np.diff(np.log(ns))
    assert np.all((0.95 < rates) & (rates < 1.1))
    assert row["cp_rms"] < 0.006
    assert row["cp_max"] < 0.012
    assert abs(row["cl_cp"] + 2 * gamma) < 0.003


def test_even_mesh_circulation_sign_and_midpoint_coordinates():
    # 162 panels put control points directly above and below the centre.
    n = 162
    row, profile = verify_cylinder(n, alpha_deg=0, gamma_circ=0.5)
    upper, lower = profile[40], profile[121]
    assert upper["theta_deg"] == pytest.approx(90)
    assert lower["theta_deg"] == pytest.approx(270)
    for point, sign in ((upper, 1), (lower, -1)):
        assert point["x"] == pytest.approx(0.5)
        assert point["y"] == pytest.approx(sign * 0.5 * np.cos(np.pi / n))
        speed = -2 * sign + 0.5 / np.pi
        assert point["vt_exact"] == pytest.approx(speed)
        assert point["vt_num"] == pytest.approx(speed, abs=0.012)
        assert point["cp_exact"] == pytest.approx(1 - speed**2)
        assert point["cp_num"] == pytest.approx(1 - point["vt_num"] ** 2)
    assert upper["cp_num"] > lower["cp_num"]
    assert row["cl_cp"] == pytest.approx(-1, abs=0.01)


@pytest.mark.parametrize("sharp,bridge", [(True, True), (False, True), (False, False)])
def test_condition_number_is_for_the_matrix_actually_solved(monkeypatch, sharp, bridge):
    xy = naca4_coords(0.02, 0.4, 0.12, 24, sharp_te=sharp)
    standard = LinearVortexPanelSolver(*xy, bridge_te=bridge)
    assert standard.condition_number is None

    solve = linalg.solve
    systems = []

    def record_solve(matrix, *args, **kwargs):
        systems.append(matrix.copy())
        return solve(matrix, *args, **kwargs)

    monkeypatch.setattr(linalg, "solve", record_solve)
    measured = LinearVortexPanelSolver(*xy, bridge_te=bridge, measure_condition=True)
    assert len(systems) == 1
    np.testing.assert_array_equal(systems[0][-1], np.r_[1, np.zeros(47), 1])
    assert measured.condition_number == pytest.approx(np.linalg.cond(systems[0]))
    np.testing.assert_allclose(standard.solve(5).cp, measured.solve(5).cp)


@pytest.mark.parametrize(
    "kwargs", [{"n": 3}, {"n": 11.1}, {"alpha_deg": np.nan}, {"gamma_circ": np.inf}]
)
def test_cylinder_rejects_invalid_inputs(kwargs):
    with pytest.raises(ValueError):
        verify_cylinder(**kwargs)
