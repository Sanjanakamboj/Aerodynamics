from pathlib import Path

import numpy as np
import pytest

from airfoil_panel import LinearVortexPanelSolver, load_xlsx_coords, naca4_coords


@pytest.mark.parametrize("sharp", [False, True])
def test_symmetry_and_reuse(sharp):
    x, y = naca4_coords(0, 0, 0.12, 80, sharp_te=sharp)
    solver = LinearVortexPanelSolver(x, y)
    r0, rm, rp = solver.solve_many([0.0, -5.0, 5.0])
    np.testing.assert_allclose([r0.cl_circ, r0.cl_cp, r0.cm_c4], 0, atol=1e-12)
    np.testing.assert_allclose(r0.cp, r0.cp[::-1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(rp.cp, rm.cp[::-1], rtol=0, atol=2e-12)
    assert rp.cl_circ == pytest.approx(-rm.cl_circ, abs=1e-12)
    assert rp.cm_c4 == pytest.approx(-rm.cm_c4, abs=1e-12)
    assert rp.cd_cp == pytest.approx(rm.cd_cp, abs=1e-12)
    assert rp.no_penetration_residual < 1e-12
    assert abs(rp.gamma[0] + rp.gamma[-1]) < 1e-12
    assert rp.cl_circ > 0.55


def test_sharp_edge_never_uses_gap_sheet():
    coords = naca4_coords(0.02, 0.4, 0.12, 160, sharp_te=True)
    sharp = LinearVortexPanelSolver(*coords).solve(5)
    assert sharp.te_gap == sharp.source_flux == 0
    np.testing.assert_equal(
        sharp.cp, LinearVortexPanelSolver(*coords, bridge_te=False).solve(5).cp
    )
    assert sharp.cl_circ == pytest.approx(0.861653, abs=1e-6)
    assert abs(sharp.cl_circ - sharp.cl_cp) < 0.003
    assert abs(sharp.cd_cp) < 0.002


def test_gap_refinement_and_legacy_reproduction():
    old_te, new_te, fixed, mismatch = [], [], [], []
    for n in (40, 80, 160, 320, 640):
        xy = naca4_coords(0.02, 0.4, 0.12, n)
        old = LinearVortexPanelSolver(*xy, bridge_te=False).solve(5)
        new = LinearVortexPanelSolver(*xy).solve(5)
        old_te.append(1 - old.gamma[0] ** 2)
        new_te.append(1 - new.gamma[0] ** 2)
        fixed.append(np.interp(0.98, new.xm[n - 1 :: -1], new.cp[n - 1 :: -1]))
        mismatch.append(abs(new.cl_circ - new.cl_cp))
        assert old.source_flux == 0
        assert new.te_gap == pytest.approx(0.00252, abs=1e-13)
        assert 0.0018 < new.source_flux < 0.0019
        assert new.no_penetration_residual < 1e-11
        assert new.cp.size == 2 * n and new.gamma.size == 2 * n + 1
        assert np.min(new.cp) > -2 and np.max(new.cp) <= 1
        assert 0 < new.cp[0] < 1 and 0 < new.cp[-1] < 1
        if n == 320:
            assert old.cl_circ == pytest.approx(0.864106462, abs=1e-8)
            assert old.cp[0] == pytest.approx(-21.9323, abs=1e-3)
            assert new.cp[0] == pytest.approx(0.507163, abs=1e-5)
            assert new.cl_circ == pytest.approx(0.864202, abs=1e-6)
            assert new.cm_c4 == pytest.approx(-0.063309, abs=1e-6)
    np.testing.assert_allclose(
        old_te, [-2.2447, -10.8386, -45.2328, -182.7776, -732.935], atol=2e-4
    )
    assert min(new_te) > 0.43 and max(new_te) < 0.46
    assert abs(fixed[-1] - fixed[-2]) < 1.0e-4
    assert fixed[-1] == pytest.approx(0.1503445, abs=2e-6)
    assert np.all(np.diff(mismatch) < 0) and mismatch[-1] < 0.0013


def test_workbook_geometry_preserved_and_old_cl_reproduced():
    x, y = load_xlsx_coords(Path(__file__).parents[1] / "Geometry.xlsx")
    xyz = np.stack((x, y))
    old = LinearVortexPanelSolver(x, y, bridge_te=False).solve(5)
    new = LinearVortexPanelSolver(x, y).solve(5)
    np.testing.assert_equal([x, y], xyz)
    assert (len(new.cp), new.te_gap) == (34, 0.0026)
    assert old.cl_circ == pytest.approx(0.8507179277)
    assert new.cl_circ == pytest.approx(0.8524769209)
    assert new.cl_cp == pytest.approx(0.8317371213)


@pytest.mark.parametrize("sharp", [True, False])
def test_exterior_velocity_against_direct_biot_savart_quadrature(sharp):
    """Evaluate sources and vortices in global coordinates, independent of panel formulas."""
    x, y = naca4_coords(0.02, 0.4, 0.12, 12, sharp_te=sharp)
    r = LinearVortexPanelSolver(x, y).solve(5)
    p = np.column_stack((x, y))
    ds = np.diff(p, axis=0)
    lengths = np.linalg.norm(ds, axis=1)
    t = ds / lengths[:, None]
    normal = np.column_stack((t[:, 1], -t[:, 0]))
    u, wt = np.polynomial.legendre.leggauss(80)
    u, wt = (u + 1) / 2, wt / 2
    points = p[:-1, None, :] + ds[:, None, :] * u[None, :, None]
    g = (1 - u) * r.gamma[:-1, None] + u * r.gamma[1:, None]
    free = np.array([np.cos(np.deg2rad(5)), np.sin(np.deg2rad(5))])
    for j in (0, 5, 11, 12, 19, 23):
        target = (p[j] + p[j + 1]) / 2
        others = np.arange(len(ds)) != j
        dr = target - points[others]
        rot = np.stack((-dr[:, :, 1], dr[:, :, 0]), axis=-1)
        weights = lengths[others, None] * g[others] * wt / (2 * np.pi * (dr**2).sum(-1))
        velocity = free + (rot * weights[:, :, None]).sum(axis=(0, 1))
        # Exterior jump plus the finite principal value from the slope.
        velocity += t[j] * (r.gamma[j] + r.gamma[j + 1]) / 4
        velocity += normal[j] * (r.gamma[j + 1] - r.gamma[j]) / (2 * np.pi)
        if not sharp:
            base = p[0] - p[-1]
            b = base / np.linalg.norm(base)
            speed = (t[-1] - t[0]) * (r.gamma[-1] - r.gamma[0]) / 4
            sigma = speed @ [b[1], -b[0]]
            vortex = speed @ b
            dr = target - (p[-1] + u[:, None] * base)
            rot = np.column_stack((-dr[:, 1], dr[:, 0]))
            weights = wt * r.te_gap / (2 * np.pi * (dr**2).sum(1))
            velocity += weights @ (dr * sigma + rot * vortex)
        assert abs(velocity @ normal[j]) < 1e-10
        assert velocity @ t[j] == pytest.approx(r.vt[j], abs=1e-10, rel=0)
        assert r.cp[j] == pytest.approx(1 - velocity @ velocity, abs=1e-10, rel=0)


def test_invalid_contours_and_angle():
    x, y = naca4_coords(0.02, 0.4, 0.12, 20)
    for bad in [
        (x, y[1:]),
        (x[::-1], y[::-1]),
        (2 * x, 2 * y),
        (x * 0, y),
        (x, np.full_like(y, np.nan)),
        (x.repeat(2), y.repeat(2)),
    ]:
        with pytest.raises(ValueError):
            LinearVortexPanelSolver(*bad)
    with pytest.raises(ValueError):
        LinearVortexPanelSolver(x, y).solve(np.inf)


def test_crossed_surface_is_rejected_before_solve():
    x, y = naca4_coords(0.02, 0.4, 0.12, 20)
    y[7] = -0.1
    with pytest.raises(ValueError, match="Self-intersecting"):
        LinearVortexPanelSolver(x, y)
