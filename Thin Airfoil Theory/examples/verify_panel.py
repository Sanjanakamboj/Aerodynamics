"""Rebuild the analytical verification data and figures. Run from the study root."""

import csv
import itertools
import platform
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import scipy

from airfoil_panel import LinearVortexPanelSolver
from airfoil_panel.joukowski import SPACINGS, Joukowski

COUNTS = (40, 80, 160, 320, 640, 1280)
ERROR_KEYS = (
    "err_cl_circ",
    "err_cl_cp",
    "err_cd",
    "err_cm",
    "cp_l1",
    "cp_rms",
    "cp_max",
    "cp_int_l1",
    "cp_int_rms",
    "cp_int_max",
)


def cp_norms(err, lengths):
    """Two length-weighted measures and the worst individual midpoint error."""
    return (
        np.average(abs(err), weights=lengths),
        np.sqrt(np.average(err**2, weights=lengths)),
        np.max(abs(err)),
    )


def fixed_station_error(section, r):
    """Compare both surfaces at the same 99 stations, without extrapolation."""
    x = np.arange(1, 100) / 100
    theta = section.theta_at_x(x)
    half = len(r.cp) // 2
    worst = 0.0
    for side, angles in (
        (slice(half - 1, None, -1), theta),
        (slice(half, None), 2 * np.pi - theta),
    ):
        xp = r.xm[side]
        if xp[0] > x[0] or xp[-1] < x[-1]:
            return None
        cp = np.interp(x, xp, r.cp[side])
        exact = 1 - section.velocity(angles, r.alpha_deg) ** 2
        worst = max(worst, np.max(abs(cp - exact)))
    return worst


def evaluate(section, n, spacing, alpha_deg=5.0):
    x, y = section.panels(n, spacing)
    solver = LinearVortexPanelSolver(x, y, measure_condition=True)
    r = solver.solve(alpha_deg)
    # Match the physical x coordinate of each control point on the same face.
    # The midpoint of two circle angles generally maps to a different x.
    theta = section.theta_at_x(r.xm)
    theta[n // 2 :] = 2 * np.pi - theta[n // 2 :]
    vt = section.velocity(theta, alpha_deg)
    cp = 1 - vt**2
    cl, cd, cm = section.loads(alpha_deg)
    error = r.cp - cp
    worst = int(np.argmax(abs(error)))
    interior = r.xm <= 0.97
    mae, rms, peak = cp_norms(error, solver.L)
    i_mae, i_rms, i_peak = cp_norms(error[interior], solver.L[interior])
    case = {"spacing": spacing, "n": n, "alpha_deg": alpha_deg, "offset": section.e}
    row = {
        **case,
        "cl_exact": cl,
        "cl_circ": r.cl_circ,
        "cl_cp": r.cl_cp,
        "cd_exact": cd,
        "cd_cp": r.cd_cp,
        "cm_exact": cm,
        "cm_c4": r.cm_c4,
        "err_cl_circ": abs(r.cl_circ - cl),
        "err_cl_cp": abs(r.cl_cp - cl),
        "err_cd": abs(r.cd_cp - cd),
        "err_cm": abs(r.cm_c4 - cm),
        "cp_l1": mae,
        "cp_rms": rms,
        "cp_max": peak,
        "cp_int_l1": i_mae,
        "cp_int_rms": i_rms,
        "cp_int_max": i_peak,
        "cp_fixed_max": fixed_station_error(section, r),
        "aftmost_x": r.xm[0],
        "opposite_velocity_signs": int(np.count_nonzero(vt * r.vt < 0)),
        "worst_x": r.xm[worst],
        "worst_side": "upper" if worst < n // 2 else "lower",
        "cond": solver.condition_number,
        "normal_residual": r.no_penetration_residual,
        "kutta_residual": abs(r.gamma[0] + r.gamma[-1]),
    }
    profile = [
        {
            **case,
            "panel": j,
            "side": "upper" if j < n // 2 else "lower",
            "x": r.xm[j],
            "y": r.ym[j],
            "length": solver.L[j],
            "cp_num": r.cp[j],
            "cp_exact": cp[j],
            "vt_num": r.vt[j],
            "vt_exact": vt[j],
        }
        for j in range(n)
    ]
    return row, profile


def convergence_study(counts=COUNTS, spacings=SPACINGS):
    counts = tuple(counts)
    if not counts or any(b <= a for a, b in itertools.pairwise(counts)):
        raise ValueError("Use strictly increasing panel counts.")
    section = Joukowski()
    summary, profiles = [], []
    for spacing in spacings:
        previous = None
        for n in counts:
            row, points = evaluate(section, n, spacing)
            for key in ERROR_KEYS:
                order = None
                if previous and previous[key] > 0 and row[key] > 0:
                    order = np.log(previous[key] / row[key]) / np.log(n / previous["n"])
                row["rate_" + key] = order
            summary.append(row)
            profiles.extend(points)
            previous = row
    return summary, profiles


def costs(rows):
    """Median setup + one solve. Keep variable runtimes out of scientific tables."""
    for row in rows:
        section = Joukowski(row["offset"])
        xy = section.panels(row["n"], row["spacing"])
        timings = []
        for _ in range(3):
            start = perf_counter()
            result = LinearVortexPanelSolver(*xy).solve(row["alpha_deg"])
            timings.append(1000 * (perf_counter() - start))
            if not np.isclose(result.cl_circ, row["cl_circ"], rtol=1e-10, atol=1e-12):
                raise ArithmeticError(
                    "The timed run did not reproduce circulation lift."
                )
        yield {
            "spacing": row["spacing"],
            "n": row["n"],
            "median_ms": median(timings),
            "repeats": len(timings),
            "platform": platform.machine(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        }


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(out=Path("results/verification")):
    from airfoil_panel.cylinder import verify_cylinder
    from airfoil_panel.section_checks import flat_plate_study, naca_study
    from examples.plot_verification import plot_verification

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows, profiles = convergence_study()
    timings = list(costs(rows))
    cylinder, cyl_profiles = [], []
    for gamma in (0.0, 0.5):
        for n in (41, 81, 161, 321, 641):
            summary, points = verify_cylinder(n=n, alpha_deg=7.0, gamma_circ=gamma)
            cylinder.append(summary)
            cyl_profiles.extend(points)
    naca, naca_profiles = naca_study()
    tables = {
        "joukowski": rows,
        "joukowski_profiles": profiles,
        "timing": timings,
        "cylinder": cylinder,
        "cylinder_profiles": cyl_profiles,
        "flat_plate": flat_plate_study(),
        "naca": naca,
        "naca_profiles": naca_profiles,
    }
    for name, table in tables.items():
        write_csv(out / f"{name}.csv", table)
        print(f"{name:22} {len(table):6} rows")
    plot_verification(rows, profiles, out)


if __name__ == "__main__":
    run()
