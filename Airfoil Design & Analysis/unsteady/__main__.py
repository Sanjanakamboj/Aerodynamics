"""Run the RC 596 URANS sweep one angle per job, then combine its diagnostics."""

import argparse
import json
import shutil
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pandas as pd

from cfd import digest

from . import (
    ANGLES,
    DT,
    ONSET_ANGLES,
    QUARTER_ANGLES,
    RE,
    STALL_ANGLES,
    START,
    STEPS,
    STRIDE,
    SUPPORTED_ANGLES,
    SWEEPS,
)
from .analysis import UNRELIABLE, analyze, onset_report, parse_history
from .comparison import compare_quarter
from .fields import sample
from .render import comparison_movie, render
from .solver import prepare_mesh, section, solve
from .transition import validate_lm


def postprocess(
    folder,
    out,
    angle,
    stats,
    steps=STEPS,
    start=START,
    dt=DT,
    stride=STRIDE,
    *,
    model="sst",
):
    out.mkdir(parents=True, exist_ok=False)
    history = parse_history(folder / "history.csv", dt, steps, model=model)
    late = history.iloc[start:]
    indices = np.arange(start, steps, stride)
    times = history.time.to_numpy()[indices]
    extras = {}
    if model == "lm":
        extras = validate_lm(folder, out, indices, late)
        for k in (1, 2):
            extras[f"lm_{k}_median_log_drop"] = float(late[f"lm_{k}_log_drop"].median())
    x, y, omega, probes = sample(folder, indices, angle, out)
    wake = pd.DataFrame({"time": times, "near": probes[:, 0], "far": probes[:, 1]})
    metrics, spectrum = analyze(late, wake)
    residuals = late.max_log_rms_flow
    metrics.update(
        angle=angle,
        model=model,
        **extras,
        reynolds=RE,
        dt=dt,
        steps=steps,
        discarded=start,
        stride=stride,
        frames=len(indices),
        max_log_rms_flow=float(residuals.max()),
        fraction_meeting_target=float((residuals <= -6.5).mean()),
        mean_inner=float(late.Inner_Iter.mean() + 1),
        geometry_sha256=digest(folder / "RC596.dat"),
        **stats,
    )
    # Keep diagnostics even if numerical quality is poor. Never interpret an
    # inner-iteration limit as an unsteady wake.
    if metrics["max_log_rms_flow"] > -5 or metrics["fraction_meeting_target"] < 0.90:
        metrics["dominant_st"] = None
        metrics["diagnosis"] = UNRELIABLE
    if metrics["cd_mean"] <= 0:
        raise ValueError("Nonpositive late mean drag")
    for name in ("case.cfg", "RC596.dat", "run.log", "history.csv", "mesh.su2"):
        shutil.copyfile(folder / name, out / name)
    history.to_csv(out / "forces.csv", index=False)
    wake.to_csv(out / "probes.csv", index=False)
    spectrum.to_csv(out / "spectrum.csv", index=False)
    print(json.dumps(metrics, allow_nan=False), flush=True)
    (out / "metrics.json").write_text(
        json.dumps(metrics, allow_nan=False, indent=2) + "\n"
    )
    render(out, angle, x, y, omega, times, section(angle), history, model=model)


def summary(root, angles=ANGLES, *, model="sst"):
    records = []
    for a in angles:
        folder = root / f"a{a}"
        data = json.loads((folder / "metrics.json").read_text())
        # The original SST artifacts predate the model column.
        if (
            "model" not in data
            and "KIND_TRANS_MODEL" not in (folder / "case.cfg").read_text()
        ):
            data["model"] = "sst"
        if (
            data["angle"] != a
            or data.get("model") != model
            or (
                model == "lm"
                and (
                    data.get("lm_snapshots") != 3
                    or len(list(folder.glob("transition_*.npz"))) != 3
                )
            )
            or data["reynolds"] != RE
            or data["dt"] != DT
            or data["steps"] != STEPS
            or data["frames"] != len(range(START, STEPS, STRIDE))
            or data["discarded"] != START
            or data["stride"] != STRIDE
            or data["geometry_sha256"] != digest(folder / "RC596.dat")
            or data["mesh_sha256"] != digest(folder / "mesh.su2")
            or not (folder / "wake.mp4").stat().st_size
        ):
            raise ValueError(f"Inconsistent output for angle {a}")
        records.append(data)
    if len({r["geometry_sha256"] for r in records}) != 1:
        raise ValueError("Different sections across angles")
    if len({r["mesh_sha256"] for r in records}) != 1:
        raise ValueError("Different meshes across angles")
    pd.DataFrame(records).to_csv(root / "comparison.csv", index=False)
    label = (
        "SST with Langtry–Menter transition (2009)"
        if model == "lm"
        else "fully turbulent SST"
    )
    lines = [
        f"# RC 596 at Re 200,000 with {label}",
        "",
        (
            f"Each video shows 2D URANS after the first {START * DT:g} chord travel times. "
            "The freestream points right. Warm colors indicate positive spanwise vorticity. "
            "Forces are synchronized with the velocity snapshots."
        ),
        "",
        "| Angle | Mean CL | Mean CD | CL std. dev. | Steps at target | St | Evidence |",
        "|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in records:
        st = r["dominant_st"]
        label = "—" if st is None else f"{st:.4f}"
        lines.append(
            f"| {r['angle']}° | {r['cl_mean']:.5f} | {r['cd_mean']:.5f} | {r['cl_std']:.5f} | {r['fraction_meeting_target']:.1%} | {label} | {r['diagnosis']} |"
        )
    if angles in (STALL_ANGLES, QUARTER_ANGLES, ONSET_ANGLES):
        lines.extend(["", *onset_report(records)])
    if model == "lm":
        lines.extend(
            [
                "",
                (
                    "Freestream turbulence intensity is 0.1% and the turbulent viscosity ratio is 10. "
                    "The flow residual target covers pressure and velocity only. The two transition residuals "
                    "are reported separately in forces.csv. Each case includes three snapshots of the transported "
                    "intermittency, effective intermittency and transition Reynolds number."
                ),
            ]
        )
        if angles == QUARTER_ANGLES:
            lines.extend(["", *compare_quarter(root, records)])
    lines.extend(
        [
            "",
            (
                "St = fc/U∞ requires a persistent peak shared by lift and both transverse velocity probes, "
                "0.25 and 0.60 chords aft of the trailing edge. A blank value leaves weak, irregular or unresolved motion open. "
                f"The frequency bin width is {1 / ((STEPS - START) * DT):.5f}. The residual target is −6.5 in log10 RMS pressure and velocity."
            ),
            "",
            (
                "These exploratory fixed-angle runs cannot establish the true transition location, grid or time-step independence, "
                "three-dimensional stall behavior or experimental accuracy. Each folder includes the mesh, settings, full solver history, "
                "probes, spectra, three velocity snapshots and the movie."
            ),
        ]
    )
    report = "\n".join(lines) + "\n"
    (root / "summary.md").write_text(report)
    print(report)


def parse_angle(raw):
    """Match the exact decimal to a preset number, keeping whole degrees as ints."""
    try:
        value = Decimal(raw)
    except InvalidOperation as exc:
        raise argparse.ArgumentTypeError("Invalid angle") from exc
    if not value.is_finite() or value not in SUPPORTED_ANGLES:
        raise argparse.ArgumentTypeError("Angle outside the available sweeps")
    return SUPPORTED_ANGLES[SUPPORTED_ANGLES.index(value)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model",
        choices=("sst", "lm"),
        default="sst",
        help="Fully turbulent SST (sst) or SST with Langtry–Menter transition (lm)",
    )
    parser.add_argument("--out", type=Path, default=Path("unsteady_results"))
    parser.add_argument(
        "--sweep",
        choices=SWEEPS,
        default="overview",
        help=(
            "Choose overview, stall (12° to 20° by 1°), quarter (13° to 15° and "
            "16° to 17° by 0.25°), or onset (8° to 13° by 0.25°)"
        ),
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--plan", action="store_true", help="Print the selected angles as JSON"
    )
    group.add_argument("--angle", type=parse_angle)
    group.add_argument("--summary", action="store_true")
    group.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    angles = SWEEPS[args.sweep]
    if args.plan:
        print(json.dumps(angles))
        return
    if args.prepare:
        prepare_mesh(args.out / "grid")
        return
    if args.summary:
        summary(args.out, angles, model=args.model)
        comparison_movie(args.out, angles, model=args.model)
        return
    if args.angle not in angles:
        parser.error(f"--angle must be one of {angles} for --sweep {args.sweep}")
    raw = args.out / "raw" / f"a{args.angle}"
    stats = solve(raw, args.angle, grid=args.out / "grid", model=args.model)
    postprocess(raw, args.out / f"a{args.angle}", args.angle, stats, model=args.model)


if __name__ == "__main__":
    main()
