from pathlib import Path

import numpy as np
import pytest
from openpyxl import Workbook

from airfoil_panel.geometry import (
    camber_line_from_surface,
    load_xlsx_coords,
    naca4_camber,
    naca4_coords,
)
from airfoil_panel.thin_airfoil import (
    thin_airfoil_from_surface,
    thin_airfoil_naca4,
    thin_airfoil_sampled,
)

WORKBOOK = Path(__file__).resolve().parents[1] / "Geometry.xlsx"


def test_workbook_geometry_and_digitized_mean_line():
    x, y = load_xlsx_coords(WORKBOOK)
    assert x.shape == y.shape == (35,)
    np.testing.assert_array_equal(x[[0, 17, -1]], [1, 0, 1])
    np.testing.assert_array_equal(y[[0, 17, -1]], [0.0013, 0, -0.0013])
    xc, yc = camber_line_from_surface(x, y)
    assert len(xc) == len(yc) == 18
    np.testing.assert_array_equal(yc[[0, -1]], [0, 0])
    r = thin_airfoil_from_surface(x, y, 5)
    np.testing.assert_allclose(
        [r.alpha_l0_deg, r.cl, r.cm_c4, r.x_cp],
        [-2.0637824595, 0.7746304272, -0.0525611231, 0.3178531611],
        rtol=0,
        atol=1e-9,
    )


def test_incomplete_coordinates_are_not_dropped(tmp_path):
    book = Workbook()
    for row in [(1, 0), (0.5, 0.1), (0, None), (0.5, -0.1), (1, 0)]:
        book.active.append(row)
    path = tmp_path / "airfoil.xlsx"
    book.save(path)
    book.close()
    with pytest.raises(ValueError, match="finite coordinate"):
        load_xlsx_coords(path)


def test_normal_thickness_preserves_mean_line_and_trailing_edge_gap():
    x, y = naca4_coords(0.02, 0.4, 0.12, 80)
    assert len(x) == len(y) == 161
    xc = 0.5 * (x[80::-1] + x[80:])
    yc = 0.5 * (y[80::-1] + y[80:])
    y_exact, slope = naca4_camber(xc, 0.02, 0.4)
    np.testing.assert_allclose(yc, y_exact, atol=1e-14)
    np.testing.assert_allclose(
        (x[80::-1] - x[80:]) + slope * (y[80::-1] - y[80:]), 0, atol=1e-14
    )
    assert np.hypot(x[0] - x[-1], y[0] - y[-1]) == pytest.approx(0.00252)
    xs, ys = naca4_coords(0.02, 0.4, 0.12, 80, sharp_te=True)
    assert xs[0] == xs[-1] == 1 and ys[0] == ys[-1] == 0


def test_exact_2412_and_undefined_center_of_pressure():
    r = thin_airfoil_naca4(0.02, 0.4, 5)
    np.testing.assert_allclose(
        [r.alpha_l0_deg, r.cl, r.cm_c4, r.x_cp],
        [-2.077240404904, 0.776106256087, -0.053119513460, 0.318443609420],
        rtol=0,
        atol=1e-12,
    )
    assert thin_airfoil_naca4(0.02, 0.4, r.alpha_l0_deg).x_cp is None


def test_symmetric_and_midchord_limits():
    symmetric = thin_airfoil_naca4(0, 0, 5)
    assert symmetric.cl == pytest.approx(2 * np.pi * np.deg2rad(5))
    assert symmetric.cm_c4 == symmetric.alpha_l0_deg == 0
    assert symmetric.x_cp == 0.25
    assert thin_airfoil_naca4(0, 0, 0).x_cp is None
    # For p = 1/2 the slope is 4m cos(theta), so only A1 is nonzero at alpha = 0.
    m = 0.03
    mid = thin_airfoil_naca4(m, 0.5, 0)
    np.testing.assert_allclose([mid.a0, mid.a1, mid.a2], [0, 4 * m, 0], atol=1e-14)
    assert mid.cm_c4 == pytest.approx(-np.pi * m)
    assert mid.alpha_l0_deg == pytest.approx(np.rad2deg(-2 * m))


@pytest.mark.parametrize("p", [0.1, 0.4, 0.7, 0.9])
def test_analytic_coefficients_match_integrated_slopes(p):
    theta = np.linspace(0, np.pi, 20001)
    _, dy = naca4_camber(0.5 * (1 - np.cos(theta)), 0.02, p)
    exact = thin_airfoil_naca4(0.02, p, -3)
    numerical = thin_airfoil_sampled(theta, dy, -3)
    np.testing.assert_allclose(
        [exact.a0, exact.a1, exact.a2],
        [numerical.a0, numerical.a1, numerical.a2],
        rtol=0,
        atol=3e-9,
    )


@pytest.mark.parametrize(
    "m,p", [(0.02, 0), (0.04, 1), (-0.2, 0.4), (np.nan, 0.1), (0, np.inf)]
)
def test_invalid_camber_parameters(m, p):
    with pytest.raises(ValueError):
        naca4_coords(m, p, 0.12, 20)
    with pytest.raises(ValueError):
        thin_airfoil_naca4(m, p, 0)


@pytest.mark.parametrize("t,n", [(0, 10), (np.nan, 10), (0.12, 1), (0.12, 10.1)])
def test_invalid_mesh(t, n):
    with pytest.raises(ValueError):
        naca4_coords(0, 0, t, n)


def test_reject_malformed_samples_and_surfaces():
    with pytest.raises(ValueError):
        thin_airfoil_naca4(0, 0, np.inf)
    with pytest.raises(ValueError):
        thin_airfoil_sampled([0, 0, np.pi], [0, 0, 0], 0)
    with pytest.raises(ValueError):
        thin_airfoil_sampled([0, 1, np.pi], [0, np.nan, 0], 0)
    x, y = load_xlsx_coords(WORKBOOK)
    with pytest.raises(ValueError):
        thin_airfoil_from_surface(x, y, 5, n_theta=1)
    with pytest.raises(ValueError):
        camber_line_from_surface(x, y[:-1])
    with pytest.raises(ValueError):
        camber_line_from_surface(x[::-1], y[::-1])
    with pytest.raises(ValueError):
        camber_line_from_surface(x[1:], y[1:])
