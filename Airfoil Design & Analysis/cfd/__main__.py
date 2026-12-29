"""Prepare shared grids and XFOIL results, solve independent angles, then match lift."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from . import LIFTS, REYNOLDS
from .solver import solve

SCALES = {"standard": 1.0, "fine": 1.4}
# Pair each angle in the refinement check. LM has its own angle brackets.
SERIES = (
    ("sst", "standard", REYNOLDS, (0.75, 1.5, 2.25, 3.0, 3.75, 4.5)),
    ("sst", "fine", (200_000,), (0.75, 1.5, 2.25, 3.0, 3.75, 4.5)),
    ("lm", "standard", REYNOLDS, (0.0, 1.0, 2.0, 3.0, 4.0, 5.0)),
)
CASES = {
    f"{model}-{mesh}-{re}-a{i}": {
        "model": model,
        "mesh": mesh,
        "reynolds": re,
        "alpha": alpha,
    }
    for model, mesh, res, angles in SERIES
    for re in res
    for i, alpha in enumerate(angles)
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def prepare(out):
    from optimization.refine import RC596

    from .compare import xfoil_reference
    from .mesh import build_mesh

    out.mkdir(parents=True, exist_ok=True)
    RC596.geometry().export_dat(out / "RC596.dat")
    xfoil_reference().to_csv(out / "xfoil.csv", index=False)
    grids = {}
    for name, scale in SCALES.items():
        path = out / f"{name}.su2"
        grids[name] = {**build_mesh(path, scale), "sha256": digest(path)}
    info = {"meshes": grids, "cases": CASES, "lift_targets": LIFTS}
    (out / "plan.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


def run_case(out, name):
    case = CASES[name]
    path = out / "cases" / name
    path.mkdir(parents=True)
    mesh = out / (case["mesh"] + ".su2")
    grid_hash = digest(mesh)
    plan = json.loads((out / "plan.json").read_text())
    if (
        plan["cases"][name] != case
        or plan["meshes"][case["mesh"]]["sha256"] != grid_hash
    ):
        raise ValueError(f"Inputs changed for {name}")
    result = solve(path, mesh, case["reynolds"], case["alpha"], case["model"])
    data = {**case, "mesh_sha256": grid_hash, **result}
    (path / "result.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print(name, data, flush=True)


def collect(out):
    """Keep missing cases in the angle sequence so interpolation cannot skip them."""
    import pandas as pd

    rows = []
    grids = {name: digest(out / f"{name}.su2") for name in SCALES}
    for name, case in CASES.items():
        path = out / "cases" / name / "result.json"
        if path.is_file():
            data = json.loads(path.read_text())
            if (
                any(data[k] != v for k, v in case.items())
                or data["mesh_sha256"] != grids[case["mesh"]]
            ):
                raise ValueError(f"Wrong case or mesh in {path}")
        else:
            data = dict(
                case,
                cl=None,
                cd=None,
                cm=None,
                iterations=None,
                yplus_max=None,
                converged=False,
                reason="missing result",
            )
        rows.append({"case": name, **data})
    return pd.DataFrame(rows)


def summarize(out):
    import pandas as pd

    from .compare import compare
    from .report import write_report

    reference = pd.read_csv(out / "xfoil.csv")
    expected = {(re, cl) for re in REYNOLDS for cl in LIFTS}
    if set(zip(reference.reynolds, reference.cl)) != expected:
        raise ValueError("Incomplete XFOIL matrix")
    polars = collect(out)
    polars.to_csv(out / "polars.csv", index=False)
    groups = []
    for (model, mesh), polar in polars.groupby(["model", "mesh"], sort=False):
        subset = reference[reference.reynolds.isin(polar.reynolds)]
        groups.append(compare(polar, subset).assign(model=model))
    matched = pd.concat(groups, ignore_index=True)
    matched.to_csv(out / "matched.csv", index=False)
    write_report(out, polars, reference, matched)
    print((out / "summary.md").read_text())
    main = matched[matched.model == "sst"]
    if not main.status.eq("ok").all() or polars.reason.eq("missing result").any():
        raise SystemExit("Incomplete SST comparison or missing case. See summary.md.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("cfd_results"))
    sub = parser.add_subparsers(required=True, dest="command")
    sub.add_parser("prepare")
    sub.add_parser("matrix")
    sub.add_parser("summarize")
    sub.add_parser("solve").add_argument("case", choices=CASES)
    args = parser.parse_args()
    if args.command == "matrix":
        print(json.dumps(list(CASES)))
    elif args.command == "prepare":
        prepare(args.out)
    elif args.command == "solve":
        run_case(args.out, args.case)
    else:
        summarize(args.out)


if __name__ == "__main__":
    main()
