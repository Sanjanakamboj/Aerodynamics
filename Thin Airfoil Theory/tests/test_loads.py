"""Conservation, frame changes and physical limits for steady section loads."""

import math

import numpy as np
import pytest

from airfoil_panel import (
    FlapSection,
    LinearVortexPanelSolver,
    Loads,
    integrate_bins,
    integrate_pressure,
    match_cl,
    naca4_coords,
)
from examples.loads import flap_rows, matched_study


def test_uniform_pressure_closed_ccw() -> None:
    x = np.array([1.0, 0.4, 0.0, 0.6, 1.0])
    y = np.array([0.0, 0.12, 0.0, -0.08, 0.0])
    ld = integrate_pressure(x, y, np.full(4, 1.75))
    assert math.isclose(ld.cx, 0.0, abs_tol=1e-13)
    assert math.isclose(ld.cy, 0.0, abs_tol=1e-13)
    assert math.isclose(ld.cm_le, 0.0, abs_tol=1e-13)


def test_signs_xcp_guard_dimensions_and_spar_split() -> None:
    x = np.array([1.0, 0.0, 0.0, 1.0, 1.0])
    y = np.array([0.1, 0.1, -0.1, -0.1, 0.1])
    ld = integrate_pressure(x, y, np.array([-1.0, 0.0, 1.0, 0.0]))
    assert math.isclose(ld.cx, 0.0, abs_tol=1e-14)
    assert math.isclose(ld.cy, 2.0, abs_tol=1e-14)
    assert math.isclose(ld.cm_le, -1.0, abs_tol=1e-14)
    assert math.isclose(ld.x_cp, 0.5, abs_tol=1e-14)
    assert math.isclose(ld.shift(0.5), 0.0, abs_tol=1e-14)
    assert Loads(0.1, 0.0, 0.0).x_cp is None
    dim = ld.dimensional(1000.0, 1.5, x_ref=0.25)
    assert math.isclose(dim.fy, 3000.0) and math.isclose(dim.m, -1125.0)
    f20, f65 = ld.spar_split(0.2, 0.65)
    assert math.isclose(f20 + f65, ld.cy, abs_tol=1e-14)
    assert math.isclose(-0.2 * f20 - 0.65 * f65, ld.cm_le, abs_tol=1e-14)
    assert math.isclose(
        (0.37 - 0.2) * f20 + (0.37 - 0.65) * f65, ld.shift(0.37), abs_tol=1e-14
    )


def test_clipping_vertical_segments_and_bin_conservation() -> None:
    x = np.array([1.02, 0.5, -0.01, 0.5, 0.5, 1.02])
    y = np.array([0.0, 0.1, 0.0, -0.1, -0.05, 0.0])
    cp = np.array([-0.8, -0.4, 0.3, 1.2, 0.5])
    total = integrate_pressure(x, y, cp)
    bins = integrate_bins(x, y, cp, [0.0, 0.25, 0.5, 0.75, 1.0])
    summed = sum(bins, Loads(0.0, 0.0, 0.0))
    assert math.isclose(summed.cx, total.cx, abs_tol=1e-13)
    assert math.isclose(summed.cy, total.cy, abs_tol=1e-13)
    assert math.isclose(summed.cm_le, total.cm_le, abs_tol=1e-13)
    sub_u = integrate_pressure([0.8, 0.2], [0.05, 0.05], [-1.0], interval=(0.5, np.inf))
    assert math.isclose(sub_u.cy, 0.3, abs_tol=1e-14) and math.isclose(
        sub_u.cm_le, -0.195, abs_tol=1e-14
    )
    v_in = integrate_pressure([0.5, 0.5], [0.0, 0.1], [2.0], interval=(0.5, 1.0))
    v_out = integrate_pressure([0.5, 0.5], [0.0, 0.1], [2.0], interval=(0.0, 0.5))
    assert math.isclose(v_in.cx, -0.2, abs_tol=1e-14) and v_out == Loads(0.0, 0.0, 0.0)


def test_flap_deflection_symmetry() -> None:
    x, y = naca4_coords(0.0, 0.0, 0.12, 80, sharp_te=True)
    r0 = FlapSection(x, y, 0.75, 0.0, 0.0).solve(0.0)
    rp = FlapSection(x, y, 0.75, 0.0, 10.0).solve(2.0)
    rm = FlapSection(x, y, 0.75, 0.0, -10.0).solve(-2.0)
    assert abs(r0.total.lift(0.0)) < 1e-10 and abs(r0.ch) < 1e-10
    assert math.isclose(rp.total.lift(2.0), -rm.total.lift(-2.0), abs_tol=1e-9)
    assert math.isclose(rp.total.cm_le, -rm.total.cm_le, abs_tol=1e-9)
    assert (
        math.isclose(rp.ch, -rm.ch, abs_tol=1e-9)
        and FlapSection(x, y, 0.75, 0.0, 10.0).solve(0.0).ch < 0.0
    )


def test_uniform_pressure_jump_on_partial_flap():
    # Unit pressure jump on a plate. The hinge cuts both panels.
    aft = integrate_pressure([1, 0, 1], [0, 0, 0], [-0.6, 0.4], interval=(0.75, np.inf))
    assert aft.cy == pytest.approx(0.25)
    assert aft.shift(0.75) == pytest.approx(-0.5 * 0.25**2)
    assert aft.x_cp == pytest.approx(0.875)
    # The y arm matters when axial load is present.
    assert Loads(0.2, 0.3, -0.1).shift(0.4, 0.05) == pytest.approx(0.01)


def test_deflected_surface_uses_material_cut_and_original_frame():
    x, y = naca4_coords(0.02, 0.4, 0.12, 160, sharp_te=True)
    h, yh = 0.75, 0.013
    section = FlapSection(x, y, h, yh, 10)
    a = match_cl(section, 0.60)
    assert a < 0
    r = section.solve(a)
    assert r.total.lift(a) == pytest.approx(0.60, abs=1e-10)
    assert r.solver_result.alpha_deg == pytest.approx(a - section.te_angle_deg)
    assert r.total.lift(a) == pytest.approx(section.chord_ratio * r.solver_result.cl_cp)
    assert r.total.drag(a) == pytest.approx(section.chord_ratio * r.solver_result.cd_cp)
    # Independently cut each straight panel and use its change in squared radius.
    arm = section.x - h + 1j * (section.y - yh)
    moment = 0.0
    for i, cp in enumerate(r.solver_result.cp):
        xa, xb = x[i : i + 2]
        if max(xa, xb) <= h:
            continue
        u, v = arm[i : i + 2]
        if min(xa, xb) < h:
            cut = u + (v - u) * (h - xa) / (xb - xa)
            if xa < h:
                u = cut
            else:
                v = cut
        moment -= cp * (abs(v) ** 2 - abs(u) ** 2) / 2
    assert r.ch == pytest.approx(moment / (1 - h) ** 2, abs=1e-12)


def test_undeflected_recovers_solver_and_lift_bracket():
    x, y = naca4_coords(0.02, 0.4, 0.12, 80, sharp_te=True)
    solver = LinearVortexPanelSolver(x, y)
    a = match_cl(solver, 0.6)
    original = solver.solve(a)
    neutral = FlapSection(x, y, 0.75, 0.012, 0).solve(a)
    assert neutral.total.lift(a) == pytest.approx(original.cl_cp)
    assert neutral.total.shift(0.25) == pytest.approx(original.cm_c4)
    with pytest.raises(ValueError):
        match_cl(solver, 0.6, (-2, 0))


def test_invalid_scaling_and_geometry():
    with pytest.raises(ValueError):
        Loads(1, 1, 0).dimensional(-1, 1)
    with pytest.raises(ValueError):
        Loads(1, 1, 0).spar_split(0.2, 0.2)
    with pytest.raises(ValueError):
        integrate_bins([0, 1], [0, 0], [0], [0, 0.5, 0.5, 1])
    with pytest.raises(ValueError):
        integrate_pressure([0, 1], [0, 0], [np.nan])
    with pytest.raises(ValueError):
        integrate_pressure([0, 1], [0, 0], [1], interval=(1, 0))
    with pytest.raises(ValueError):
        integrate_pressure([0, 1], [0, 0], [1, 2])
    with pytest.raises(ValueError):
        FlapSection(*naca4_coords(0.02, 0.4, 0.12, 40), 0.75, 0, 10)
    with pytest.raises(ValueError):
        FlapSection(*naca4_coords(0.02, 0.4, 0.12, 40, True), 0.75, 0, 10, seal_width=0)


def test_equal_lift_camber_changes_torque_direction():
    t = matched_study()
    assert [len(t[k]) for k in ("matched", "axes", "strips")] == [84, 840, 1200]
    primary = [
        r
        for r in t["matched"]
        if r["cl_target"] == 0.6 and r["n_panels"] == 1280 and r["model"] == "sharp"
    ]
    assert [r["lift_N_m"] for r in primary] == pytest.approx([900] * 3)
    assert [r["m30_Nm_m"] for r in primary] == pytest.approx(
        [51.895, -66.469, -183.801], abs=0.001
    )
    for r in primary:
        sub = [
            s
            for s in t["strips"]
            if s["airfoil"] == r["airfoil"] and s["cl_target"] == 0.6
        ]
        for field in ("fx_N_m", "fy_N_m", "lift_N_m", "m30_Nm_m"):
            assert sum(s[field] for s in sub) == pytest.approx(r[field], abs=1e-9)
        assert r["m30_Nm_m"] == pytest.approx(
            (0.30 - r["x_cp"]) * r["fy_N_m"] * r["chord_m"]
        )


def test_flap_modes_and_hinge_scaling():
    rows = list(flap_rows(320, (0.75,)))
    assert len(rows) == 10
    for r in rows:
        assert r["H_Nm_m"] == pytest.approx(1000 * 0.375**2 * r["ch"])
        if r["mode"] == "retrimmed":
            assert r["cl"] == pytest.approx(0.6)
    assert rows[-2]["cl"] > 1.30
    assert rows[-2]["H_Nm_m"] < rows[-1]["H_Nm_m"] < 0
