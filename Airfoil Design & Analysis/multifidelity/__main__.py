"""Screen CST designs, run matched transition CFD sweeps, and select a section."""

import argparse
import json
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from cfd import REYNOLDS, SCALES, digest
from cfd.solver import solve

from . import ANGLES, DESIGNS

# Each runner solves the same condition for all three sections in separate folders.
# Reserve the finer mesh for the central Reynolds number.
BATCHES = {
    f"{mesh}-{re}-a{i}": {"mesh": mesh, "reynolds": re, "alpha": alpha, "model": "lm"}
    for mesh, numbers in (("standard", REYNOLDS), ("fine", (200_000,)))
    for re in numbers
    for i, alpha in enumerate(ANGLES)
}


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def prepare(out):
    from cfd.mesh import build_mesh

    from .screen import select

    designs = select(out)
    info = {}
    for name in DESIGNS:
        design = designs[name]
        geometry = design.geometry()
        dat = out / f"{name}.dat"
        geometry.export_dat(dat)
        grids = {}
        for mesh, scale in SCALES.items():
            path = out / f"{name}-{mesh}.su2"
            stats = build_mesh(path, scale, design=design)
            grids[mesh] = {**stats, "sha256": digest(path)}
        info[name] = {
            "geometry_sha256": digest(dat),
            "cst": geometry.meta,
            "grids": grids,
        }
    if len({v["geometry_sha256"] for v in info.values()}) != len(DESIGNS):
        raise ValueError("Duplicate section in the CFD plan")
    write_json(
        out / "plan.json",
        {
            "designs": info,
            "batches": BATCHES,
            "xfoil_sha256": digest(out / "xfoil.csv"),
        },
    )


def load_plan(out):
    plan = json.loads((out / "plan.json").read_text())
    if plan["batches"] != BATCHES or set(plan["designs"]) != set(DESIGNS):
        raise ValueError("Incorrect CFD matrix")
    if plan["xfoil_sha256"] != digest(out / "xfoil.csv"):
        raise ValueError("XFOIL inputs changed")
    return plan


def inputs(out, plan, batch, name):
    case = BATCHES[batch]
    mesh = case["mesh"]
    grid = out / f"{name}-{mesh}.su2"
    design = plan["designs"][name]
    grid_hash = digest(grid)
    section_hash = digest(out / f"{name}.dat")
    if (
        design["grids"][mesh]["sha256"] != grid_hash
        or design["geometry_sha256"] != section_hash
    ):
        raise ValueError(f"Geometry or mesh changed for {name}")
    return grid, {
        **case,
        "design": name,
        "mesh_sha256": grid_hash,
        "geometry_sha256": section_hash,
    }


def run_batch(out, batch):
    plan = load_plan(out)

    def run(name):
        mesh, case = inputs(out, plan, batch, name)
        folder = out / "cases" / batch / name
        folder.mkdir(parents=True)
        # Allow up to 70 minutes per attempt on a runner shared by three sections.
        result = solve(
            folder, mesh, case["reynolds"], case["alpha"], case["model"], timeout=4200
        )
        record = {**case, **result}
        write_json(folder / "result.json", record)
        print(json.dumps(record, allow_nan=False), flush=True)

    with ThreadPoolExecutor(max_workers=len(DESIGNS)) as pool:
        list(pool.map(run, DESIGNS))


def collect(out):
    import pandas as pd

    plan = load_plan(out)
    rows = []
    for batch in BATCHES:
        for name in DESIGNS:
            _, case = inputs(out, plan, batch, name)
            path = out / "cases" / batch / name / "result.json"
            if path.is_file():
                data = json.loads(path.read_text())
                if (
                    any(data[k] != v for k, v in case.items())
                    or type(data["converged"]) is not bool
                ):
                    raise ValueError(f"Wrong result for {batch}/{name}")
            else:
                data = dict(
                    case,
                    converged=False,
                    reason="missing result",
                    cl=None,
                    cd=None,
                    cm=None,
                    iterations=None,
                    yplus_max=None,
                )
            rows.append({"batch": batch, **data})
    return pd.DataFrame(rows)


def finish(out):
    import pandas as pd

    from .rank import summarize

    polars = collect(out)
    polars.to_csv(out / "polars.csv", index=False)
    winner = summarize(out, polars, pd.read_csv(out / "xfoil.csv"))
    if polars.reason.eq("missing result").any():
        raise SystemExit("One or more CFD jobs are missing. No design exported.")
    shutil.copyfile(out / f"{winner}.dat", out / "best.dat")
    write_json(
        out / "best_cst.json",
        {"design": winner, **load_plan(out)["designs"][winner]["cst"]},
    )
    print((out / "summary.md").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("multifidelity_results"))
    sub = parser.add_subparsers(required=True, dest="command")
    search = sub.add_parser("screen")
    search.add_argument("--seed", required=True, type=int)
    search.add_argument("--generations", type=int, default=7, choices=range(1, 26))
    sub.add_parser("prepare")
    sub.add_parser("matrix")
    sub.add_parser("solve").add_argument("batch", choices=BATCHES)
    sub.add_parser("compare")
    args = parser.parse_args()
    if args.command == "matrix":
        print(json.dumps(list(BATCHES)))
        return
    args.out.mkdir(parents=True, exist_ok=True)
    if args.command == "screen":
        from .screen import screen

        result = screen(args.out, args.seed, args.generations)
        write_json(args.out / f"evolution-{args.seed}.json", result)
        print(result)
    elif args.command == "prepare":
        prepare(args.out)
    elif args.command == "solve":
        run_batch(args.out, args.batch)
    else:
        finish(args.out)


if __name__ == "__main__":
    main()
