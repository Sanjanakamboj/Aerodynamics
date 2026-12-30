import numpy as np
import pytest

from airfoil_panel import LinearVortexPanelSolver, naca4_coords
from airfoil_panel.section_checks import flat_plate_study, naca_study


def test_flat_plate_circulation_limit():
    rows = flat_plate_study()
    assert len(rows) == 8
    for n in (320, 640):
        cases = [r for r in rows if r["n"] == n]
        assert [r["t_c"] for r in cases] == [0.03, 0.01, 0.003, 0.001]
        assert all(r["gap"] == 0.0 for r in cases)
        assert np.all(np.diff([r["err_cl_circ"] for r in cases]) < 0)
        thin = cases[-1]
        assert thin["cl_exact"] == pytest.approx(0.547615682268)
        assert thin["cl_tat"] == pytest.approx(0.548311355616)
        assert thin["err_cl_circ"] < 5e-4
    assert abs(rows[3]["cl_circ"] - rows[7]["cl_circ"]) < 1e-5


@pytest.fixture(scope="module")
def naca():
    return naca_study()


@pytest.mark.parametrize("section", ["NACA0012", "NACA2412"])
@pytest.mark.parametrize("edge", ["sharp", "finite"])
def test_section_convergence(naca, section, edge):
    rows, _ = naca
    series = [r for r in rows if r["section"] == section and r["edge"] == edge]
    assert [r["n"] for r in series] == [80, 160, 320, 640, 1280]
    assert all((r["gap"] > 0) == (edge == "finite") for r in series)
    assert np.all(np.diff([r["lift_mismatch"] for r in series]) < 0)
    for key, tol in (
        ("cl_circ", 1e-5),
        ("cm_c4", 1e-4),
        ("upper_cp_98", 1e-4),
        ("lower_cp_98", 1e-4),
    ):
        assert abs(series[-1][key] - series[-2][key]) < tol
    if section == "NACA0012":
        assert abs(series[-1]["alpha_l0_deg"]) < 1e-9
        assert series[-1]["cm_tat"] == 0
    else:
        assert -2.2 < series[-1]["alpha_l0_deg"] < -2.1
        assert series[-1]["alpha_l0_tat_deg"] == pytest.approx(-2.077240405)


def test_zero_lift_and_slope_from_independent_incidence_points(naca):
    rows, _ = naca
    for row in rows:
        if row["n"] != 160:
            continue
        m, p = (0, 0) if row["section"] == "NACA0012" else (0.02, 0.4)
        xy = naca4_coords(m, p, 0.12, 80, sharp_te=row["edge"] == "sharp")
        solver = LinearVortexPanelSolver(*xy)
        a = row["alpha_l0_deg"]
        delta = 0.001
        left, zero, right = solver.solve_many((a - delta, a, a + delta))
        assert abs(zero.cl_circ) < 1e-11
        derivative = (right.cl_circ - left.cl_circ) / (2 * np.deg2rad(delta))
        assert row["slope_at_l0_per_rad"] == pytest.approx(derivative, abs=1e-8)


def test_naca_profile_data_preserve_panel_order_and_fixed_station(naca):
    rows, profiles = naca
    assert len(rows) == 20
    assert len(profiles) == sum(r["n"] for r in rows) == 9920
    start = 0
    for row in rows:
        n = row["n"]
        points = profiles[start : start + n]
        start += n
        assert [p["panel"] for p in points] == list(range(n))
        for key in ("section", "edge", "n", "alpha_deg"):
            assert {p[key] for p in points} == {row[key]}
        for side in ("upper", "lower"):
            face = [p for p in points if p["side"] == side]
            assert len(face) == n // 2
            face.sort(key=lambda p: p["x"])
            cp = np.interp(0.98, [p["x"] for p in face], [p["cp"] for p in face])
            assert row[f"{side}_cp_98"] == pytest.approx(cp)
