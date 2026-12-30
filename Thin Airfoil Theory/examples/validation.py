"""Rebuild experimental comparisons offline from the checked-in measurements."""

import csv
from itertools import product
from math import isfinite
from pathlib import Path

import numpy as np

from airfoil_panel.geometry import naca4_coords
from airfoil_panel.validation import (
    CONFIGS,
    SECTIONS,
    evaluate_forces,
    evaluate_pressure,
    force_metrics,
    group_rows,
    residual_stats,
)
from examples.verify_panel import write_csv

DATA = Path(__file__).resolve().parents[1] / "data"
WIND = DATA / "wind_tunnel"


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def force_data():
    """Keep separate tunnel series, including the digitised WSU grit markers."""
    rows = []
    for r in read_rows(WIND / "forces.csv"):
        rows.append(
            {
                "series": r["series"],
                "section": r["section"],
                "re": int(r["re"]),
                "mach": float(r["mach"]) if r["mach"] else None,
                "alpha_deg": float(r["alpha_deg"]),
                "cl_exp": float(r["cl"]),
                "cm_exp": float(r["cm_c4"]),
                "cd_exp": float(r["cd"]),
            }
        )
    for r in read_rows(WIND / "wsu_force.csv"):
        rows.append(
            {
                "series": "wsu",
                "section": "NACA2412",
                "re": 2200000,
                "mach": 0.13,
                "alpha_deg": float(r["alpha_deg"]),
                "cl_exp": float(r["cl_exp"]),
                "cm_exp": float(r["cm_c4_exp"]),
                "cd_exp": None,
            }
        )
    return rows


def pressure_data():
    rows = []
    alpha = None
    for line in (WIND / "CP_Gregory_expdata.dat").read_text().splitlines():
        if line.startswith("zone"):
            alpha = float(line.split("alpha=")[1].split('"')[0])
        elif line.strip() and not line.startswith(("#", "variables")):
            if alpha is None:
                raise ValueError("Missing angle for pressure observations.")
            x, cp = map(float, line.split())
            rows.append(
                {
                    "series": "gregory",
                    "section": "NACA0012",
                    "re": 2880000,
                    "mach": None,
                    "alpha_deg": alpha,
                    "side": "upper",
                    "x": x,
                    "cp_exp": cp,
                    "x_sep": None,
                }
            )
    sep = {
        float(r["alpha_deg"]): float(r["x_sep"])
        for r in read_rows(WIND / "wsu_separation.csv")
    }
    for r in read_rows(WIND / "wsu_pressure.csv"):
        a = float(r["alpha_deg"])
        rows.append(
            {
                "series": "wsu",
                "section": "NACA2412",
                "re": 2200000,
                "mach": 0.13,
                "alpha_deg": a,
                "side": r["side"],
                "x": float(r["x_c"]),
                "cp_exp": float(r["cp_exp"]),
                "x_sep": sep[a],
            }
        )
    return rows


def attach_reference(forces, references):
    """Pair the frozen XFOIL run by series, section and exact published angle."""

    def key(r):
        return r["series"], r["section"], float(r["alpha_deg"])

    index = {key(r): r for r in references}
    if (
        len(index) != len(references)
        or len(index) != len(forces)
        or index.keys() != {key(r) for r in forces}
    ):
        raise ValueError("Reference keys must match the tunnel rows one-to-one.")
    result = []
    for r in forces:
        ref = index[key(r)]
        status = ref["viscous_status"]
        requested = r["series"] in ("ladson120", "wsu")
        if (requested and status not in ("ok", "failed")) or (
            not requested and status != "not_requested"
        ):
            raise ValueError("Unexpected viscous run status.")
        row = {**r, "viscous_status": status}
        for name in ("cl_xfoil", "cm_xfoil", "cl_viscous", "cm_viscous"):
            if name.endswith("_viscous") and status != "ok":
                if ref[name]:
                    raise ValueError("Unsolved points require blank coefficients.")
                row[name] = None
            else:
                value = float(ref[name])
                if not isfinite(value):
                    raise ValueError("Nonfinite reference value.")
                row[name] = value
        result.append(row)
    return result


def paired_reference_metrics(forces):
    """Compare models with the tunnel on precisely the converged viscous subset."""
    scores = []
    for (series,), rows in group_rows(forces, "series").items():
        if all(r["viscous_status"] == "not_requested" for r in rows):
            continue
        for q, model in product(("cl", "cm"), ("panel", "xfoil", "viscous")):
            scores.append(
                {
                    "series": series,
                    "model": model,
                    "quantity": q,
                    **residual_stats(
                        [r["alpha_deg"] for r in rows],
                        [
                            r[f"{q}_{model}"] if r["viscous_status"] == "ok" else None
                            for r in rows
                        ],
                        [r[f"{q}_exp"] for r in rows],
                    ),
                }
            )
    return scores


def check_ordinates():
    """Compare against Report 824 at fixed physical x on each face."""
    n = CONFIGS["panel"][0] // 2
    x, y = naca4_coords(*SECTIONS["NACA2412"], n)
    nose = np.argmin(x)
    rows = []
    for side, branch in (("upper", slice(nose, None, -1)), ("lower", slice(n, None))):
        for r in read_rows(WIND / "tr824_2412.csv"):
            station = float(r["x_pct"]) / 100
            published = float(r[side + "_pct"]) / 100
            generated = np.interp(
                station, x[branch], y[branch], left=np.nan, right=np.nan
            )
            if not np.isfinite(generated):
                raise ValueError("Reference station outside surface.")
            rows.append(
                {
                    "side": side,
                    "x": station,
                    "y_published": published,
                    "y_generated": generated,
                    "delta_y": generated - published,
                }
            )
    return rows


def sensitivity(pressures):
    """Uniform shifts in the digitised WSU points, without re-fitting any model."""
    subset = [r for r in pressures if r["series"] == "wsu"]
    rows = []
    for dx, dc in product((-0.006, 0.0, 0.006), (-0.02, 0.0, 0.02)):
        shifted = [dict(r, x=r["x"] + dx, cp_exp=r["cp_exp"] + dc) for r in subset]
        _, scores = evaluate_pressure(shifted)
        rows.extend(
            {"shift_x": dx, "shift_cp": dc, **s}
            for s in scores
            if s["model"] == "panel"
        )
    return rows


def run(out=Path("results/validation")):
    from examples.plot_validation import plot_validation

    forces = attach_reference(
        evaluate_forces(force_data()), read_rows(DATA / "xfoil" / "reference.csv")
    )
    errors, fits = force_metrics(forces)
    raw = pressure_data()
    pressures, scores = evaluate_pressure(raw)
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in {
        "forces": forces,
        "force_metrics": errors,
        "lift_fits": fits,
        "pressure": pressures,
        "pressure_metrics": scores,
        "geometry": check_ordinates(),
        "digitisation": sensitivity(raw),
        "paired_xfoil": paired_reference_metrics(forces),
    }.items():
        write_csv(out / f"{name}.csv", rows)
    plot_validation(forces, pressures, out)
    matched = sum(r["status"] == "matched" for r in pressures)
    print(f"{len(forces)} force points, {matched}/{len(pressures)} matched pressures.")
    print(f"Saved tables and plots to {out}")


if __name__ == "__main__":
    run()
