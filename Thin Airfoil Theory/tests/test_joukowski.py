import csv

import numpy as np
import pytest
from scipy.integrate import quad_vec

from airfoil_panel import Joukowski
from airfoil_panel.joukowski import SPACINGS
from examples.verify_panel import convergence_study, evaluate, write_csv


@pytest.mark.parametrize("spacing", SPACINGS)
def test_geometry_and_same_side_inverse(spacing):
    section = Joukowski()
    x, y = section.panels(160, spacing)
    np.testing.assert_equal(x[[0, 80, 160]], [1, 0, 1])
    np.testing.assert_equal(y[[0, 80, 160]], [0, 0, 0])
    assert np.all(np.diff(x[:81]) < 0) and np.all(y[1:80] > 0)
    np.testing.assert_equal(x, x[::-1])
    np.testing.assert_equal(y, -y[::-1])
    upper = section.theta_at_x(x[:81])
    np.testing.assert_allclose(
        section.coordinates(upper), x[:81] + 1j * y[:81], atol=2e-13, rtol=0
    )
    if spacing == "uniform-x":
        np.testing.assert_allclose(np.diff(x[:81]), -1 / 80, atol=1e-14)
    if spacing == "cosine-x":
        np.testing.assert_allclose(
            x[:81], 0.5 * (1 + np.cos(np.linspace(0, np.pi, 81))), atol=1e-14
        )


def test_cusp_stagnation_and_lift():
    foil = Joukowski()
    a = np.deg2rad(5)
    theta = np.array([0, np.pi, np.pi + 2 * a, 2 * np.pi])
    speed = foil.velocity(theta, 5)
    np.testing.assert_allclose(
        speed[[0, -1]], [-np.cos(a) / 1.09, np.cos(a) / 1.09], atol=1e-14
    )
    np.testing.assert_allclose(
        1 - speed**2,
        [0.16471351190463, -0.53031921411809, 1, 0.16471351190463],
        atol=1e-12,
        rtol=0,
    )
    np.testing.assert_allclose(
        foil.loads(5), [0.59283165603369, 0, -0.001930044986598], atol=1e-13, rtol=0
    )


@pytest.mark.parametrize("e", [0.05, 0.09, 0.12])
@pytest.mark.parametrize("alpha", [-5.0, 0.0, 5.0, 10.0])
def test_complex_potential_pressure_integral(e, alpha):
    """Check the closed forms independently using the uncombined potential derivative."""
    a = np.deg2rad(alpha)
    radius = 1 + e
    left = -(1 + 2 * e) - 1 / (1 + 2 * e)
    c = 2 - left
    foil = Joukowski(e)

    def integrate(theta):
        rel = radius * np.exp(1j * theta)
        z = rel - e
        xy = (z + 1 / z - left) / c
        jac = 1 - 1 / z**2
        dw = 1j * rel * jac / c
        speed = (
            np.exp(-1j * a)
            - radius**2 * np.exp(1j * a) / rel**2
            + 2j * radius * np.sin(a) / rel
        ) / jac
        signed = (speed * dw).real / abs(dw)
        cp = 1 - abs(speed) ** 2
        force = 1j * cp * dw
        wind = force * np.exp(-1j * a)
        moment = -((xy - 0.25).conjugate() * force).imag
        return np.array(
            [wind.imag, wind.real, moment, abs(signed - foil.velocity(theta, alpha))]
        )

    values, _ = quad_vec(integrate, 0, 2 * np.pi, epsabs=1e-11, epsrel=1e-11)
    np.testing.assert_allclose(values, [*foil.loads(alpha), 0], rtol=0, atol=1e-10)


def test_two_mesh_sequences_have_distinct_convergence_behaviour():
    a, b = "uniform-theta", "sqrt-theta"
    rows, profiles = convergence_study((320, 640, 1280), (a, b))
    assert len(profiles) == 2 * (320 + 640 + 1280)
    standard, root = rows[2], rows[-1]
    assert standard["err_cl_circ"] < 2e-6
    assert 1.95 < standard["rate_err_cl_circ"] < 2.05
    assert 0.95 < standard["rate_err_cl_cp"] < 1.05
    assert standard["cp_max"] > standard["cp_int_max"]
    assert standard["cond"] > 1.0e9 and root["cond"] < 2.0e5
    assert root["err_cl_circ"] < 0.0005 and root["err_cl_cp"] < 0.0007
    assert root["err_cd"] < 0.0002 and root["err_cm"] < 6e-5
    assert root["cp_max"] < 0.016 and root["cp_fixed_max"] < 0.006
    assert root["opposite_velocity_signs"] == 0
    assert 0.95 < root["rate_cp_max"] < 1.1
    for row in rows:
        assert row["normal_residual"] < 1e-8 and row["kutta_residual"] < 1e-10
        assert row["cp_l1"] <= row["cp_rms"] <= row["cp_max"]


def test_profile_export_and_uncovered_stations(tmp_path):
    row, profile = evaluate(Joukowski(), 80, "sqrt-theta")
    assert row["cp_fixed_max"] is None
    path = tmp_path / "pressure.csv"
    write_csv(path, profile)
    with path.open(encoding="utf-8") as file:
        points = list(csv.DictReader(file))
    assert [p["side"] for p in points] == ["upper"] * 40 + ["lower"] * 40
    err = np.array([float(p["cp_num"]) - float(p["cp_exact"]) for p in points])
    lengths = np.array([float(p["length"]) for p in points])
    assert row["cp_max"] == pytest.approx(np.max(abs(err)))
    assert row["cp_rms"] == pytest.approx(
        np.sqrt(np.dot(lengths, err**2) / sum(lengths))
    )


def test_reject_undefined_inputs():
    for bad in (0, -0.1, np.nan, np.inf):
        with pytest.raises(ValueError):
            Joukowski(bad)
    foil = Joukowski()
    for n in (2, 21, 4.5):
        with pytest.raises(ValueError):
            foil.panels(n)
    with pytest.raises(ValueError):
        foil.panels(80, "unknown")
    with pytest.raises(ValueError):
        foil.theta_at_x([-0.1, 0.5])
    with pytest.raises(ValueError):
        foil.velocity(2 * np.pi + 0.01, 5)
    with pytest.raises(ValueError):
        convergence_study((80, 80))
