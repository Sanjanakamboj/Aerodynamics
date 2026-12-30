"""Rebuild the static section load study with python -m examples.loads."""

from itertools import product
from pathlib import Path

import numpy as np

from airfoil_panel import (
    LinearVortexPanelSolver,
    naca4_camber,
    naca4_coords,
    thin_airfoil_naca4,
)
from airfoil_panel.loads import (
    FlapSection,
    Loads,
    integrate_bins,
    integrate_pressure,
    match_cl,
)
from airfoil_panel.validity import MIN_NORMAL
from examples.validation import force_data
from examples.verify_panel import write_csv

C_REF, Q_REF = 1.5, 1000.0
FORCE = Q_REF * C_REF
MOMENT = Q_REF * C_REF**2
AIRFOILS = (("0012", 0.0, 0.0), ("2412", 0.02, 0.4), ("4412", 0.04, 0.4))
TARGETS = (0.2, 0.4, 0.6, 0.8)
MESHES = (320, 640, 1280)
AXES = tuple(i / 100 for i in range(15, 61, 5))
HINGES = (0.7, 0.75, 0.8)
DEFLECTIONS = (-10, -5, 0, 5, 10)
BASE_CL = 0.60
SEAL = 0.05


def _verify_equal(actual, expected, limit=1e-10):
    if not np.allclose(actual, expected, atol=limit, rtol=0):
        raise ArithmeticError(f"Section balance failed for {actual} vs {expected}")


def _load_row(key, ld, alpha, cl, *, circulation=None, residual=None):
    """Assign equivalent normal loads to the spars with axial force on y=0."""
    front, rear = ld.spar_split(0.20, 0.65)
    _verify_equal(
        [cl, front + rear, -0.20 * front - 0.65 * rear],
        [key["cl_target"], ld.cy, ld.cm_le],
    )
    return {
        **key,
        "alpha_deg": alpha,
        "cl": cl,
        "cl_circ": circulation,
        "cd_residual": residual,
        "cx": ld.cx,
        "cy": ld.cy,
        "cm_le": ld.cm_le,
        "cm_c4": ld.shift(0.25),
        "x_cp": ld.x_cp,
        "q_Pa": Q_REF,
        "chord_m": C_REF,
        "lift_N_m": cl * FORCE,
        "fx_N_m": ld.cx * FORCE,
        "fy_N_m": ld.cy * FORCE,
        "spar20_N_m": front * FORCE,
        "spar65_N_m": rear * FORCE,
        "m30_Nm_m": ld.shift(0.30) * MOMENT,
        "m35_Nm_m": ld.shift(0.35) * MOMENT,
    }


def strip_rows(key, x, y, cp, alpha, total):
    """One per cent chord bins, with additive forces and moments per metre span."""
    edges = np.linspace(0, 1, 101)
    bins = integrate_bins(x, y, cp, edges)
    check = sum(bins, Loads(0, 0, 0))
    _verify_equal([check.cx, check.cy, check.cm_le], [total.cx, total.cy, total.cm_le])
    for lo, hi, b in zip(edges[:-1], edges[1:], bins, strict=True):
        yield {
            **key,
            "x_lo": lo,
            "x_hi": hi,
            "x_mid": 0.5 * (lo + hi),
            "cx": b.cx,
            "cy": b.cy,
            "cm_le": b.cm_le,
            "dcy_dx": b.cy / (hi - lo),
            "fx_N_m": b.cx * FORCE,
            "fy_N_m": b.cy * FORCE,
            "lift_N_m": b.lift(alpha) * FORCE,
            "m30_Nm_m": b.shift(0.30) * MOMENT,
        }


def matched_study():
    matched, strips, axes = [], [], []

    def record(key, ld, alpha, cl, **extra):
        matched.append(_load_row(key, ld, alpha, cl, **extra))
        for x_ea in AXES:
            axes.append(
                {
                    **key,
                    "x_ea": x_ea,
                    "x_cp": ld.x_cp,
                    "cm_ea": ld.shift(x_ea),
                    "m_ea_Nm_m": ld.shift(x_ea) * MOMENT,
                }
            )

    for name, m, p in AIRFOILS:
        # First-order thin airfoil theory neglects the axial component.
        tat = thin_airfoil_naca4(m, p, 0.0)
        for target in TARGETS:
            key = {
                "airfoil": name,
                "model": "tat",
                "n_panels": None,
                "cl_target": target,
            }
            alpha = tat.alpha_l0_deg + np.rad2deg(target / (2 * np.pi))
            record(key, Loads(0.0, target, tat.cm_c4 - 0.25 * target), alpha, target)
        for model, n in product(("sharp", "gap"), MESHES):
            x, y = naca4_coords(m, p, 0.12, n // 2, sharp_te=model == "sharp")
            solver = LinearVortexPanelSolver(x, y)
            for target in TARGETS:
                key = {
                    "airfoil": name,
                    "model": model,
                    "n_panels": n,
                    "cl_target": target,
                }
                alpha = match_cl(solver, target)
                r = solver.solve(alpha)
                ld = integrate_pressure(x, y, r.cp)
                _verify_equal(
                    [ld.lift(alpha), ld.drag(alpha), ld.shift(0.25)],
                    [r.cl_cp, r.cd_cp, r.cm_c4],
                )
                record(key, ld, alpha, r.cl_cp, circulation=r.cl_circ, residual=r.cd_cp)
                if model == "sharp" and n == MESHES[-1]:
                    strips.extend(strip_rows(key, x, y, r.cp, alpha, ld))
    return {"matched": matched, "axes": axes, "strips": strips}


def flap_rows(n, hinges=HINGES, seal=SEAL):
    """NACA 2412 at fixed clean incidence and at equal pressure lift."""
    m, p = 0.02, 0.4
    x, y = naca4_coords(m, p, 0.12, n // 2, sharp_te=True)
    a_base = match_cl(LinearVortexPanelSolver(x, y), BASE_CL)
    for h, delta in product(hinges, DEFLECTIONS):
        yh = float(naca4_camber(h, m, p)[0])
        section = FlapSection(x, y, h, yh, delta, seal_width=seal)
        for mode, a in (("fixed", a_base), ("retrimmed", match_cl(section, BASE_CL))):
            fr = section.solve(a)
            total = fr.total
            cl = total.lift(a)
            r = fr.solver_result
            ratio = section.chord_ratio
            # The flow solver works in the rotated, normalised deflected frame.
            theta = np.deg2rad(r.alpha_deg)
            cy_rot = r.cl_cp * np.cos(theta) + r.cd_cp * np.sin(theta)
            _verify_equal(
                [cl, total.drag(a), total.cm_le],
                [
                    ratio * r.cl_cp,
                    ratio * r.cd_cp,
                    ratio**2 * (r.cm_c4 - 0.25 * cy_rot),
                ],
            )
            if mode == "retrimmed" or delta == 0:
                _verify_equal(cl, BASE_CL)
            hinge = fr.flap.dimensional(Q_REF, C_REF, h, yh).m
            _verify_equal(hinge, fr.ch * MOMENT * (1 - h) ** 2)
            yield {
                "airfoil": "2412",
                "n_panels": n,
                "h": h,
                "yh": yh,
                "delta_deg": delta,
                "seal_width": seal,
                "mode": mode,
                "alpha_deg": a,
                "cl": cl,
                "cl_circ": ratio * r.cl_circ,
                "cd_residual": ratio * r.cd_cp,
                "cm_c4": total.shift(0.25),
                "x_cp": total.x_cp if abs(total.cy) >= MIN_NORMAL else None,
                "lift_N_m": FORCE * cl,
                "m30_Nm_m": total.shift(0.30) * MOMENT,
                "flap_cx": fr.flap.cx,
                "flap_cy": fr.flap.cy,
                "flap_chord_m": (1 - h) * C_REF,
                "ch": fr.ch,
                "H_Nm_m": hinge,
            }


def run_study():
    from examples.load_checks import hinge_benchmark
    from examples.load_reference import interpolate_phase4_rows

    tables = matched_study()
    tables["flaps"] = list(flap_rows(MESHES[-1]))
    sensitivity = [row for n in MESHES[:-1] for row in flap_rows(n)]
    for width in (0.03, 0.08):
        sensitivity.extend(flap_rows(MESHES[-1], (0.75,), width))
    tables["flap_sensitivity"] = sensitivity
    tables["joukowski"] = hinge_benchmark()
    refs = interpolate_phase4_rows(force_data(), BASE_CL)
    for r in refs:
        for station in ("30", "35"):
            cm = r["cm" + station]
            r[f"m{station}_Nm_m"] = None if cm is None else cm * MOMENT
    tables["tunnel"] = refs
    return tables


def run(out=Path("results/loads")):
    from examples.plot_loads import save_all_plots

    tables = run_study()
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        write_csv(out / f"{name}.csv", rows)
        print(f"{name}  {len(rows)} rows")
    save_all_plots(tables, out)


if __name__ == "__main__":
    run()
