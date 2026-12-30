"""Compare the same physical windows across fixed-mesh RC 596 time steps."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from cfd import digest
from unsteady import RE
from unsteady.analysis import UNRELIABLE, analyze
from unsteady.solver import build_config

from . import ANGLES, GEOM_SHA256, MESH_SHA256, RATES, WINDOWS, case_dir

BASELINE = Path(__file__).with_name("onset-52770229750.csv")
BASELINE_SHA256 = "a2ad38f9c80781b551c16b070cd0f93e68b7a091d858e86e7ef8d17fa998c152"
PROBE_RATE = 25


def slice_window(forces, probes, rate, lo, hi):
    """Check both time grids and return samples in (lo, hi] by integer index."""
    if rate not in RATES or (lo, hi) not in WINDOWS:
        raise ValueError("Unsupported rate or window")
    # SU2 writes step zero at dt. The first retained frame is at 24 + dt.
    for data, time in (
        (forces, np.arange(1, 72 * rate + 1) / rate),
        (probes, 24 + 1 / rate + np.arange(48 * PROBE_RATE) / PROBE_RATE),
    ):
        if len(data) != len(time) or not np.allclose(
            data.time, time, rtol=0, atol=1e-10
        ):
            raise ValueError("Incorrect time grid or sample count")
        if not np.isfinite(data.to_numpy(dtype=float)).all():
            raise ValueError("Nonfinite history")
    return (
        forces.iloc[lo * rate : hi * rate],
        probes.iloc[(lo - 24) * PROBE_RATE : (hi - 24) * PROBE_RATE],
    )


def _window(forces, probes, rate, lo, hi):
    fw, pw = slice_window(forces, probes, rate, lo, hi)
    metrics, _ = analyze(fw, pw)
    rms = fw.max_log_rms_flow
    fraction = (rms <= -6.5).mean()
    withheld = rms.max() > -5 or fraction < 0.9
    if withheld:
        metrics.update(dominant_st=None, diagnosis=UNRELIABLE)
    both = (
        not withheld
        and metrics["near_persistent"]
        and metrics["far_persistent"]
        and abs(metrics["near_peak_st"] - metrics["far_peak_st"])
        <= 1 / (hi - lo) + 1e-12
    )
    return {
        "window": f"{lo}-{hi}",
        "withheld": withheld,
        "wake_both_bin": both,
        "max_log_rms_flow": rms.max(),
        "fraction_meeting_target": fraction,
        "startup_cap_hits": (forces.Inner_Iter.iloc[: 24 * rate] == 79).sum(),
        "window_cap_hits": (fw.Inner_Iter == 79).sum(),
        "lm_1_median_log_drop": fw.lm_1_log_drop.median(),
        "lm_2_median_log_drop": fw.lm_2_log_drop.median(),
        **metrics,
    }


def _case(folder, angle, rate):
    meta = json.loads((folder / "metrics.json").read_text())
    settings = {
        "angle": angle,
        "model": "lm",
        "reynolds": RE,
        "dt": 1 / rate,
        "steps": 72 * rate,
        "discarded": 24 * rate,
        "stride": rate // PROBE_RATE,
        "frames": 48 * PROBE_RATE,
        "lm_snapshots": 3,
        "geometry_sha256": GEOM_SHA256,
        "mesh_sha256": MESH_SHA256,
    }
    config = build_config(angle, 72 * rate, 1 / rate, rate // PROBE_RATE, model="lm")
    if (
        any(meta.get(k) != v for k, v in settings.items())
        or digest(folder / "mesh.su2") != MESH_SHA256
        or digest(folder / "RC596.dat") != GEOM_SHA256
        or (folder / "case.cfg").read_text() != config
    ):
        raise ValueError(f"Inconsistent configuration in {folder.name}")
    forces = pd.read_csv(folder / "forces.csv", float_precision="round_trip")
    probes = pd.read_csv(folder / "probes.csv", float_precision="round_trip")
    if not np.allclose(
        forces.max_log_rms_flow, forces[["rms[P]", "rms[U]", "rms[V]"]].max(axis=1)
    ):
        raise ValueError(f"Inconsistent residuals in {folder.name}")
    for lo, hi in WINDOWS:
        metrics = _window(forces, probes, rate, lo, hi)
        if (lo, hi) == (24, 72) and any(
            not np.isclose(metrics[k], meta[k], rtol=1e-9, atol=1e-12)
            for k in ("cl_mean", "cd_mean", "cl_std", "near_std", "far_std")
        ):
            raise ValueError(f"Inconsistent forces or probes in {folder.name}")
        yield {"angle": angle, "rate": rate, "dt": 1 / rate, **metrics}


def _repeatability(table):
    """Compare fresh control runs with their archived first sampling windows."""
    if digest(BASELINE) != BASELINE_SHA256:
        raise ValueError("Unexpected onset reference file")
    old = (
        pd.read_csv(BASELINE, float_precision="round_trip")
        .set_index("angle")
        .loc[list(ANGLES)]
    )
    current = table[(table.rate == 50) & (table.window == "24-48")].set_index("angle")
    if (
        not old.mesh_sha256.eq(MESH_SHA256).all()
        or not old.geometry_sha256.eq(GEOM_SHA256).all()
    ):
        raise ValueError("Unexpected onset mesh or section")
    output = pd.DataFrame({"withheld": current.withheld})
    for metric in (
        "cl_mean",
        "cd_mean",
        "cl_std",
        "near_std",
        "far_std",
        "dominant_st",
    ):
        output[f"previous_{metric}"] = old[metric]
        output[f"current_{metric}"] = current[metric]
        if metric != "dominant_st":
            output[f"delta_{metric}"] = (current[metric] - old[metric]).where(
                ~current.withheld
            )
    return output


def _degrees(values):
    return ", ".join(f"{a:g}°" for a in values) or "None"


def _peak(group):
    if group.withheld.any():
        return "Withheld"
    peaks = group.loc[group.cl_mean == group.cl_mean.max(), "angle"]
    text = f"{group.cl_mean.max():.5f} at {_degrees(peaks)}"
    if len(peaks) != 1 or peaks.iloc[0] in (ANGLES[0], ANGLES[-1]):
        text += " (stall unresolved)"
    elif any(
        group.loc[group[c] == group[c].max(), "angle"].tolist() != peaks.tolist()
        for c in ("cl_first_half", "cl_second_half")
    ):
        text += " (ranking changes or ties between halves)"
    return text


def summarize(root: Path):
    """Require all eighteen cases before reporting the nine window comparisons."""
    cases = [(case_dir(root, r, a), a, r) for r in RATES for a in ANGLES]
    missing = [d.name for d, _, _ in cases if not (d / "metrics.json").is_file()]
    if missing:
        raise FileNotFoundError(f"Missing cases {', '.join(missing)}")
    table = pd.DataFrame(row for args in cases for row in _case(*args))
    repeat = _repeatability(table)
    lines = [
        "# RC 596 time-step sensitivity at Re 200,000",
        "",
        (
            "Each run uses the same grid and SST with Langtry–Menter transition. "
            "Windows exclude the left endpoint and include the right in chord travel times."
        ),
        "",
        "| Δt | Window | Highest sampled mean CL | Both wake probes | Lift and both probes | Withheld angles |",
        "|---:|---:|---|---|---|---|",
    ]
    for (rate, window), group in table.groupby(["rate", "window"], sort=False):
        wake = _degrees(group.angle[group.wake_both_bin])
        shared = _degrees(group.angle[group.dominant_st.notna()])
        held = _degrees(group.angle[group.withheld])
        lines.append(
            f"| {1 / rate:.6f} | {window} | {_peak(group)} | {wake} | {shared} | {held} |"
        )
    lines += [
        "",
        (
            "The wake columns list every angle with persistent peaks agreeing within one frequency bin. "
            "The first detection can lie at the sweep boundary or disappear at higher angles. "
            "Check both shorter windows for changes in lift ranking and persistence before inferring onset."
        ),
        "",
        (
            "The flow residual check covers pressure and velocity. Windows with fewer than 90% of steps at −6.5 "
            "or a worst log RMS above −5 are withheld. Transition residual drops are reported separately."
        ),
        "",
        (
            "The repeatability CSV compares the 24–48 control window with [run 52770229750]"
            "(https://github.com/Sanjanakamboj/Aerodynamics/actions/runs/52770229750). "
            "Deltas subtract the archived value from the new value."
        ),
    ]
    out = root / "report"
    out.mkdir(exist_ok=True)
    table.to_csv(out / "windows.csv", index=False)
    repeat.to_csv(out / "repeatability.csv")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    return table
