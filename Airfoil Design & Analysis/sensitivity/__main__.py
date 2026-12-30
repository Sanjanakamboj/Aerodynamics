"""Run one fixed-mesh SST + LM case, or compare the complete sensitivity study."""

import argparse
import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from cfd import digest
from optimization.refine import RC596
from unsteady.__main__ import parse_angle, postprocess
from unsteady.solver import build_config

from . import ANGLES, GEOM_SHA256, MESH_SHA256, RATES, case_dir

MESH = Path(__file__).with_name("mesh.su2.gz")


def prepare_case(raw: Path, angle: float, rate: int):
    """Restore the archived mesh including its original point and element ordering."""
    if angle not in ANGLES or rate not in RATES:
        raise ValueError("Unsupported angle or rate")
    mesh = raw / "mesh.su2"
    geometry = raw / "RC596.dat"
    with gzip.open(MESH, "rb") as src, mesh.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    RC596.geometry().export_dat(geometry)
    if digest(mesh) != MESH_SHA256 or digest(geometry) != GEOM_SHA256:
        raise ValueError("Unexpected mesh or RC 596 geometry")

    # Discard 24 convective units. Save 25 snapshots per unit at every resolution.
    steps, start, dt, stride = 72 * rate, 24 * rate, 1 / rate, rate // 25
    cfg = build_config(angle, steps, dt, stride, model="lm")
    (raw / "case.cfg").write_text(cfg)
    return steps, start, dt, stride


def run_case(angle: float, rate: int, root: Path):
    out = case_dir(root, rate, angle)
    if out.exists():
        raise FileExistsError(out)
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"raw-{out.name}-", dir=root) as tmp:
        raw = Path(tmp)
        steps, start, dt, stride = prepare_case(raw, angle, rate)
        stats = {"mesh_sha256": MESH_SHA256, "steps_per_chord": rate}
        print(
            f"{out.name} | {steps} steps | dt = {dt:.10g} | mesh {MESH_SHA256}",
            flush=True,
        )
        log = raw / "run.log"
        # Keep the same two SU2 threads as the onset sweep. The refined cases
        # can exceed the original short sweep's four-hour solver timeout.
        with log.open("w") as stream:
            result = subprocess.run(
                [os.environ["SU2_CFD"], "-t", "2", "case.cfg"],
                cwd=raw,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=False,
                timeout=330 * 60,
            )
        text = log.read_text()
        if (
            result.returncode
            or "Exit Success (SU2_CFD)" not in text
            or "dual time stepping strategy (second order in time)" not in text
        ):
            raise RuntimeError(f"SU2 failed for {out.name}\n{text[-4000:]}")
        postprocess(raw, out, angle, stats, steps, start, dt, stride, model="lm")
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("study"))
    parser.add_argument("--angle", type=parse_angle, choices=ANGLES)
    parser.add_argument(
        "--rate", type=int, choices=RATES, help="Physical steps per c/U"
    )
    parser.add_argument("--summary", action="store_true")
    args = parser.parse_args(argv)
    if args.summary and args.angle is None and args.rate is None:
        from .report import summarize

        summarize(args.out)
    elif not args.summary and args.angle is not None and args.rate is not None:
        run_case(args.angle, args.rate, args.out)
    else:
        parser.error("Use --angle and --rate together, or --summary alone")


if __name__ == "__main__":
    main()
