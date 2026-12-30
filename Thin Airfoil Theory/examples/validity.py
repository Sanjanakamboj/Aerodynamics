"""Run the NACA agreement study from the Thin Airfoil Theory directory."""

import itertools
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from airfoil_panel.validity import (
    ANGLES,
    COUNTS,
    TOL_CL,
    TOL_CM,
    classify_joint,
    compare_fine_prev,
    evaluate_mesh,
    mesh_audit_row,
    section_grid,
)
from examples.verify_panel import write_csv

STATUSES = ("within", "outside", "borderline", "unresolved")


def run_sweep(sections=None, alphas=ANGLES, counts=COUNTS):
    """Keep the final comparison and a diagnostic row for every mesh."""
    counts, alphas = tuple(counts), tuple(alphas)
    if len(counts) < 2 or any(a >= b for a, b in itertools.pairwise(counts)):
        raise ValueError("Use two or more increasing panel counts.")
    cases, meshes = [], []
    for m, p, t in section_grid() if sections is None else sections:
        name = f"NACA{round(100 * m)}{round(10 * p)}{round(100 * t):02d}"
        for edge in ("sharp", "finite"):
            key = {"section": name, "m": m, "p": p, "t": t, "edge": edge}
            prev = None
            for n in counts:
                mesh = evaluate_mesh(m, p, t, n, alphas, edge=edge)
                meshes.append({**key, **mesh_audit_row(mesh, prev)})
                if n == counts[-1]:
                    for row in compare_fine_prev(mesh, prev):
                        cases.append({**key, "n": n, "n_prev": prev.n, **row})
                prev = mesh
    return cases, meshes


def summaries(cases):
    """Overall tolerance sensitivity and thickness/incidence counts per edge."""
    groups = defaultdict(list)
    for row in cases:
        groups[row["edge"], row["t"], row["alpha_deg"]].append(row)
    cells = []
    for (edge, t, alpha), rows in sorted(groups.items()):
        counts = Counter(r["status"] for r in rows)
        cells.append(
            {
                "edge": edge,
                "t": t,
                "alpha_deg": alpha,
                "total": len(rows),
                **{s: counts[s] for s in STATUSES},
            }
        )
    limits = []
    for edge in ("sharp", "finite"):
        rows = [r for r in cases if r["edge"] == edge]
        for factor in (0.5, 1, 2):
            cl, cm = TOL_CL * factor, TOL_CM * factor
            counts = Counter(
                classify_joint(
                    r["err_cl"],
                    r["step_cl"],
                    r["err_cm"],
                    r["step_cm"],
                    cl,
                    cm,
                    imbalance=r["imbalance"],
                )
                for r in rows
            )
            limits.append(
                {
                    "edge": edge,
                    "tol_cl": cl,
                    "tol_cm": cm,
                    "total": len(rows),
                    **{s: counts[s] for s in STATUSES},
                }
            )
    return cells, limits


def refine_flagged(cases):
    """Check ambiguous decisions at twice the final resolution, separately."""
    groups = defaultdict(list)
    for r in cases:
        if r["status"] in ("borderline", "unresolved"):
            groups[r["m"], r["p"], r["t"], r["edge"], r["n"]].append(r)
    checks = []
    for (m, p, t, edge, n), group in groups.items():
        angles = [r["alpha_deg"] for r in group]
        prev = evaluate_mesh(m, p, t, n, angles, edge=edge)
        fine = evaluate_mesh(m, p, t, 2 * n, angles, edge=edge)
        for original, row in zip(group, compare_fine_prev(fine, prev), strict=True):
            checks.append(
                {
                    "section": original["section"],
                    "edge": edge,
                    "n": 2 * n,
                    "n_prev": n,
                    "original_status": original["status"],
                    **row,
                }
            )
    return checks


def metric_summary(cases, meshes):
    """Use one value per section for the slope and zero-lift angle."""
    result = []
    n = max(r["n"] for r in meshes)
    for edge in ("sharp", "finite"):
        angles = [r for r in cases if r["edge"] == edge]
        sections = [r for r in meshes if r["edge"] == edge and r["n"] == n]
        for rows, fields in (
            (angles, ("err_cl", "err_cm", "err_x_ac", "err_x_cp")),
            (sections, ("err_alpha_l0_deg", "err_slope_per_rad")),
        ):
            for field in fields:
                values = np.array([r[field] for r in rows if r[field] is not None])
                result.append(
                    {
                        "edge": edge,
                        "n": n,
                        "metric": field,
                        "total": len(rows),
                        "available": len(values),
                        "median": np.median(values) if values.size else None,
                        "rms": np.sqrt(np.mean(values**2)) if values.size else None,
                        "p95": np.quantile(values, 0.95) if values.size else None,
                        "maximum": np.max(values) if values.size else None,
                    }
                )
    return result


def save_tables(out, cases, meshes):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    cells, limits = summaries(cases)
    for name, rows in (
        ("cases", cases),
        ("meshes", meshes),
        ("coverage", cells),
        ("tolerances", limits),
        ("metrics", metric_summary(cases, meshes)),
    ):
        write_csv(out / f"{name}.csv", rows)
        print(f"{name:16} {len(rows):6} rows")


def run(out=Path("results/validity")):
    from examples.plot_validity import plot_validity

    cases, meshes = run_sweep()
    save_tables(out, cases, meshes)
    checks = refine_flagged(cases)
    if checks:
        write_csv(Path(out) / "refinement.csv", checks)
        print(f"refinement       {len(checks):6} rows")
    plot_validity(cases, Path(out))


if __name__ == "__main__":
    run()
