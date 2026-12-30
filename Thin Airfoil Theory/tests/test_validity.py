"""Checks of load agreement, angle derivatives and exported study data."""

import csv
import math

import numpy as np
import pytest

from airfoil_panel import LinearVortexPanelSolver, naca4_coords, thin_airfoil_naca4
from airfoil_panel.validity import (
    ANGLES,
    COUNTS,
    _quad_deriv,
    classify_joint,
    compare_fine_prev,
    evaluate_mesh,
    mesh_audit_row,
    section_grid,
)
from examples.validity import (
    STATUSES,
    metric_summary,
    refine_flagged,
    run_sweep,
    save_tables,
)


def test_parameter_grid():
    sections = list(section_grid())
    assert len(sections) == len(set(sections)) == 43 * 12
    assert {(m, p) for m, p, _ in sections if m == 0} == {(0.0, 0.0)}
    assert {p for m, p, _ in sections if m} == {i / 10 for i in range(2, 9)}
    assert {m for m, _, _ in sections} == {i / 100 for i in range(7)}
    assert {t for _, _, t in sections} == {i / 100 for i in range(2, 25, 2)}
    assert ANGLES == tuple(range(-8, 16))
    assert COUNTS == (40, 80, 160, 320, 640, 1280)


def test_decision_band_and_numerical_veto():
    assert classify_joint(0.05, 0, 0.01, 0) == "within"
    assert classify_joint(0.035, 0.01, 0.007, 0.002, imbalance=0.01) == "within"
    assert classify_joint(0, 0.0101, 0, 0) == "unresolved"
    assert classify_joint(0.10, 0, 0, 0.0021) == "unresolved"
    assert classify_joint(0.055, 0.002, 0, 0) == "outside"
    assert classify_joint(0, 0, 0.012, 0.001) == "outside"
    assert classify_joint(0.051, 0.002, 0, 0) == "borderline"
    assert classify_joint(0, 0, 0.009, 0.0015) == "borderline"
    assert classify_joint(0, 0, 0, 0, imbalance=0.01001) == "unresolved"
    assert classify_joint(math.nan, 0, 0, 0) == "unresolved"
    with pytest.raises(ValueError):
        classify_joint(0, 0, 0, 0, tol_cl=0)


def test_exact_derivative_for_second_harmonic():
    def q(a):
        return 0.13 - 0.42 * np.cos(2 * a) + 3.14 * np.sin(2 * a)

    a = np.radians(ANGLES)
    expected = 0.84 * np.sin(2 * a) + 6.28 * np.cos(2 * a)
    np.testing.assert_allclose(
        _quad_deriv(q(0), q(np.pi / 4), q(np.pi / 2), a), expected, rtol=0, atol=1e-12
    )


@pytest.mark.parametrize("edge", ["sharp", "finite"])
def test_direct_pressure_translation_and_derivatives(edge):
    # Check the zero-moment and zero-local-derivative points independently,
    # integrating surface loads about a translated origin.
    m, p, t, n = 0.02, 0.4, 0.12, 160
    mesh = evaluate_mesh(m, p, t, n, (-8, 0, 5, 15), edge=edge)
    solver = LinearVortexPanelSolver(
        *naca4_coords(m, p, t, n // 2, sharp_te=edge == "sharp")
    )

    def moments(a, x):
        r = solver.solve(a)
        fx, fy = -r.cp * solver.nx * solver.L, -r.cp * solver.ny * solver.L
        return fy.sum(), (r.ym * fx - (r.xm - x) * fy).sum()

    h = 0.0001
    for a, row in mesh.angles.items():
        normal, mc = moments(a, row["x_cp"])
        assert row["cn"] == pytest.approx(normal, abs=1e-13)
        assert abs(mc) < 1e-12
        d = (moments(a + h, row["x_ac"])[1] - moments(a - h, row["x_ac"])[1]) / (
            2 * math.radians(h)
        )
        assert abs(d) < 1e-8
    a0 = mesh.alpha_l0_deg
    left, zero, right = solver.solve_many((a0 - h, a0, a0 + h))
    assert abs(zero.cl_circ) < 1e-12
    slope = (right.cl_circ - left.cl_circ) / (2 * math.radians(h))
    assert mesh.slope_per_rad == pytest.approx(slope, abs=1e-8)


def test_zero_lift_and_mask_on_either_model():
    fine = evaluate_mesh(0, 0, 0.02, 160, (-4, 0, 4))
    prev = evaluate_mesh(0, 0, 0.02, 80, (-4, 0, 4))
    minus, zero, plus = compare_fine_prev(fine, prev)
    assert abs(fine.alpha_l0_deg) < 1e-10
    assert fine.slope_per_rad == pytest.approx(2 * math.pi, rel=0.05)
    assert minus["cl_circ"] == pytest.approx(-plus["cl_circ"], abs=1e-11)
    assert plus["x_ac"] == pytest.approx(plus["x_cp"], abs=1e-10)
    assert zero["err_x_cp"] is None and zero["err_cl"] < 1e-10
    assert zero["status"] == "within"
    # On this cambered section the two loads cross 0.1 at different angles.
    angles = (-5.1, -3.35)
    args = (0.04, 0.4, 0.12)
    f = evaluate_mesh(*args, 320, angles)
    c = evaluate_mesh(*args, 160, angles)
    rows = compare_fine_prev(f, c)
    assert abs(rows[0]["cn"]) < 0.1 <= abs(rows[0]["cl_tat"])
    assert abs(rows[1]["cl_tat"]) < 0.1 <= abs(rows[1]["cn"])
    for row in rows:
        assert all(
            row[k] is None for k in ("x_cp_tat", "x_cp", "err_x_cp", "step_x_cp")
        )


def test_root_below_sweep_and_unclipped_intersection():
    symmetric = evaluate_mesh(0, 0, 0.12, 160, (0, 5))
    assert mesh_audit_row(symmetric)["root_in_range"]
    mesh = evaluate_mesh(0.06, 0.8, 0.24, 160)
    row = mesh_audit_row(mesh)
    assert row["alpha_l0_deg"] < -8 and not row["root_in_range"]
    assert mesh.angles[-8]["x_cp"] > 1
    assert mesh.angles[-8]["x_ac"] < 0.35
    assert row["max_step_cl"] is None


def test_mesh_sweep_and_csv_roundtrip(tmp_path):
    cases, meshes = run_sweep(
        [(0.0, 0.0, 0.02), (0.02, 0.4, 0.12)], alphas=(0, 5), counts=(40, 80, 160)
    )
    assert len(cases) == 8 and len(meshes) == 12
    save_tables(tmp_path, cases, meshes)
    with (tmp_path / "cases.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert rows[0]["x_cp"] == rows[0]["err_x_cp"] == ""
    row = next(
        r
        for r in rows
        if r["section"] == "NACA2412"
        and r["edge"] == "finite"
        and r["alpha_deg"] == "5"
    )
    tat = thin_airfoil_naca4(0.02, 0.4, 5)
    direct = LinearVortexPanelSolver(*naca4_coords(0.02, 0.4, 0.12, 80)).solve(5)
    assert float(row["err_cl"]) == abs(tat.cl - direct.cl_circ)
    assert float(row["err_cm"]) == abs(tat.cm_c4 - direct.cm_c4)
    for name, size in (("coverage", 8), ("tolerances", 6)):
        with (tmp_path / f"{name}.csv").open() as f:
            summary = list(csv.DictReader(f))
        assert len(summary) == size
        for r in summary:
            assert sum(int(r[k]) for k in STATUSES) == int(r["total"])


def test_reject_mismatched_meshes_and_invalid_grid():
    args = (0.02, 0.4, 0.12)
    fine = evaluate_mesh(*args, 80)
    for other in [
        fine,
        evaluate_mesh(*args, 40, edge="finite"),
        evaluate_mesh(*args, 40, (0,)),
        evaluate_mesh(0, 0, 0.12, 40),
    ]:
        with pytest.raises(ValueError):
            compare_fine_prev(fine, other)
    for n, angles in [(41, ANGLES), (40, ()), (40, (0, 0)), (40, (np.nan,))]:
        with pytest.raises(ValueError):
            evaluate_mesh(*args, n, angles)
    with pytest.raises(ValueError):
        evaluate_mesh(*args, 40, edge="open")
    with pytest.raises(ValueError):
        run_sweep([args], counts=(160, 80))


def test_original_airfoil_window_at_unit_degree_steps():
    cases, meshes = run_sweep([(0.02, 0.4, 0.12)], counts=(640, 1280))
    for edge in ("sharp", "finite"):
        rows = [r for r in cases if r["edge"] == edge and r["status"] == "within"]
        assert [r["alpha_deg"] for r in rows] == list(range(-7, 2))
    five = next(r for r in cases if r["edge"] == "sharp" and r["alpha_deg"] == 5)
    assert five["err_cl"] == pytest.approx(0.085584, abs=1e-6)
    assert five["err_cm"] == pytest.approx(0.009584, abs=1e-6)
    assert five["step_cl"] < 1e-5 and five["step_cm"] < 5e-5
    metrics = metric_summary(cases, meshes)
    assert len(metrics) == 12
    for r in metrics:
        assert r["n"] == 1280
        assert r["total"] == (
            1 if r["metric"] in {"err_slope_per_rad", "err_alpha_l0_deg"} else 24
        )


def test_refinement_preserves_primary_decisions_and_masks_empty_metric():
    cases, meshes = run_sweep([(0.0, 0.0, 0.02)], alphas=(0,), counts=(40, 80))
    positions = [r for r in metric_summary(cases, meshes) if r["metric"] == "err_x_cp"]
    assert all(r["available"] == 0 and r["rms"] is None for r in positions)
    assert refine_flagged(cases) == []
    flagged = [
        {**cases[0], "status": "borderline"},
        {**cases[1], "status": "unresolved"},
    ]
    checks = refine_flagged(flagged)
    assert [r["original_status"] for r in checks] == ["borderline", "unresolved"]
    assert [r["edge"] for r in checks] == ["sharp", "finite"]
    assert all(
        r["n_prev"] == 80 and r["n"] == 160 and r["status"] == "within" for r in checks
    )
    assert [r["status"] for r in flagged] == ["borderline", "unresolved"]
