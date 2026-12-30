"""Reduce SU2 inner iterations and check for persistent, shared wake frequencies."""

import numpy as np
import pandas as pd
from scipy.signal import detrend

from . import ONSET_ANGLES, QUARTER_ANGLES, QUARTER_WINDOWS, STALL_ANGLES
from .transition import LM_RESIDUALS

UNRELIABLE = "Inconclusive inner convergence"
FLOW = ["rms[P]", "rms[U]", "rms[V]"]


def parse_history(csv_path, dt, steps, *, model="sst"):
    """Return the last inner iterate of each completed physical time step."""
    if not np.isfinite(dt) or dt <= 0 or steps < 1 or int(steps) != steps:
        raise ValueError("Expected a positive time step and step count")
    rows = pd.read_csv(csv_path, skipinitialspace=True)
    rows.columns = rows.columns.str.strip()
    keys = ["Time_Iter", "Inner_Iter", "CL", "CD", "CMz", *FLOW]
    if model == "lm":
        keys.extend(LM_RESIDUALS)
    elif model != "sst" or any(col in rows for col in LM_RESIDUALS):
        raise ValueError("Unexpected model or LM residuals in SST history")
    if not rows.columns.is_unique or not set(keys).issubset(rows.columns):
        raise ValueError("Missing or duplicate SU2 history fields")
    rows = rows.apply(pd.to_numeric)
    if rows.empty or not np.isfinite(rows.to_numpy()).all():
        raise ValueError("Empty or nonfinite SU2 history")

    # Do not sort or drop invalid rows. An interrupted run must remain detectable.
    time = rows.Time_Iter.to_numpy()
    inner = rows.Inner_Iter.to_numpy()
    start = np.r_[True, np.diff(time) != 0]
    if not np.array_equal(time[start], np.arange(steps)):
        raise ValueError("Missing or out-of-order physical time steps")
    if (inner[start] != 0).any() or (np.diff(inner)[~start[1:]] != 1).any():
        raise ValueError("Discontinuous inner iterations")

    last = rows.loc[np.r_[start[1:], True], keys].reset_index(drop=True)
    # SU2 numbers its first completed step zero.
    if model == "lm":
        for k, col in enumerate(LM_RESIDUALS, start=1):
            last[f"lm_{k}_log_drop"] = rows.loc[start, col].to_numpy() - last[col]
    last.insert(2, "time", (last.Time_Iter + 1) * dt)
    last["max_log_rms_flow"] = last[FLOW].max(axis=1)
    return last


def _spacing(frame, columns):
    if len(frame) < 4 or not np.isfinite(frame[["time", *columns]].to_numpy()).all():
        raise ValueError("Expected at least four finite samples per signal")
    intervals = np.diff(frame.time.to_numpy())
    dt = float(intervals.mean())
    if dt <= 0 or not np.allclose(intervals, dt, rtol=1e-8, atol=1e-12):
        raise ValueError("Expected a uniform, increasing time grid")
    return dt


def _spectrum(values, dt):
    """Return native FFT bins and one-sided Hann-corrected sinusoid amplitudes."""
    n = len(values)
    window = np.hanning(n)
    transform = np.fft.rfft(detrend(values - values.mean()) * window)
    amplitude = 2 * abs(transform[1:]) / window.sum()
    if n % 2 == 0:
        amplitude[-1] /= 2
    st = np.fft.rfftfreq(n, dt)[1:]  # Unit chord and freestream speed.
    index = int(amplitude.argmax())
    power = abs(transform[1:]) ** 2
    fraction = float(power[index] / power.sum()) if power.sum() else 0.0
    return st, amplitude, float(st[index]), float(amplitude[index]), fraction


def _signal(name, values, dt):
    st, amplitude, peak, height, fraction = _spectrum(values, dt)
    resolution = float(st[0])
    # These are screening heuristics, not a physical shedding threshold.
    # Require four cycles and at least eight samples per cycle. A transient
    # confined to one half, drift, or a broad noisy spectrum must not qualify.
    persistent = (
        len(values) >= 32
        and peak >= 4 * resolution
        and peak * dt <= 0.125
        and fraction >= 0.15
        and height >= 1e-3
    )
    if persistent:
        halves = [_spectrum(part, dt) for part in np.array_split(values, 2)]
        heights = [h[3] for h in halves]
        persistent = min(heights) >= 0.4 * max(heights) and all(
            abs(freq - peak) <= bins[0] and strength >= 0.15 and amp >= 1e-3
            for bins, _, freq, amp, strength in halves
        )
    metrics = {
        f"{name}_std": float(values.std()),
        f"{name}_peak_st": peak if height > 1e-12 else None,
        f"{name}_peak_amplitude": height,
        f"{name}_peak_power_fraction": fraction,
        f"{name}_persistent": bool(persistent),
        f"{name}_bin_width": resolution,
    }
    return metrics, pd.DataFrame({"signal": name, "st": st, "amplitude": amplitude})


def analyze(history, wake):
    """Compare lift and both transverse probes over the same post-startup window.

    A shared persistent spectral line supports a periodic wake interpretation.
    Its absence does not rule out weaker, irregular or under-resolved shedding.
    """
    dt = _spacing(history, ["CL", "CD"])
    stride = _spacing(wake, ["near", "far"])
    indices = (wake.time.to_numpy() - history.time.iloc[0]) / dt
    if (
        not np.allclose(indices, np.rint(indices), rtol=0, atol=1e-7)
        or indices[0] < -1e-7
        or indices[-1] > len(history) - 1 + 1e-7
        or indices[0] * dt > stride + 1e-7
        or (len(history) - 1 - indices[-1]) * dt > stride + 1e-7
    ):
        raise ValueError("Mismatched wake and force sampling windows")
    metrics = {
        "cl_mean": float(history.CL.mean()),
        "cl_first_half": float(history.CL.iloc[: len(history) // 2].mean()),
        "cl_second_half": float(history.CL.iloc[len(history) // 2 :].mean()),
        "cd_mean": float(history.CD.mean()),
        "cl_ptp": float(np.ptp(history.CL.to_numpy())),
        "t_start": float(history.time.iloc[0]),
        "t_end": float(history.time.iloc[-1]),
    }
    signals = {
        "cl": (history.CL, dt),
        "near": (wake.near, stride),
        "far": (wake.far, stride),
    }
    spectra = []
    for name, (samples, spacing) in signals.items():
        result, spectrum = _signal(name, samples.to_numpy(dtype=float), spacing)
        spectra.append(spectrum)
        metrics.update(result)

    metrics["dominant_st"] = None
    metrics["diagnosis"] = "No common persistent peak resolved"
    if all(metrics[f"{name}_persistent"] for name in signals):
        peaks = [metrics[f"{name}_peak_st"] for name in signals]
        width = max(metrics[f"{name}_bin_width"] for name in signals)
        if max(peaks) - min(peaks) <= width + 1e-12:
            metrics["dominant_st"] = metrics["cl_peak_st"]
            metrics["diagnosis"] = "Persistent peak in lift and both wake probes"
    return metrics, pd.concat(spectra, ignore_index=True)


def onset_report(records):
    """Report discrete observations only for a complete, reliable fine sweep."""
    angles = tuple(r["angle"] for r in records)
    if angles not in (STALL_ANGLES, QUARTER_ANGLES, ONSET_ANGLES):
        raise ValueError("Expected a complete stall, quarter or onset sweep in order")
    for row in records:
        st = row["dominant_st"]
        if not np.isfinite(row["cl_mean"]) or (
            st is not None and (not np.isfinite(st) or st <= 0)
        ):
            raise ValueError("Invalid lift or Strouhal number")
    bad = [f"{r['angle']}°" for r in records if r["diagnosis"] == UNRELIABLE]
    if bad:
        return [
            f"- Onset estimates withheld due to poor inner convergence at {', '.join(bad)}."
        ]

    if angles in (STALL_ANGLES, ONSET_ANGLES):
        return [_lift_report(records), _wake_report(records)]
    split = len(QUARTER_WINDOWS[0])
    low, high = records[:split], records[split:]
    lines = [
        "- The two quarter-degree windows leave 15° to 16° unsampled between endpoints.",
        _lift_report(low, scope=" from 13° to 15°"),
    ]
    if any(r["dominant_st"] is not None for r in low):
        lines.append(_wake_report(low))
    lines.append(_wake_report(high, scope=" in the 16° to 17° window"))
    return lines


def _lift_report(records, scope=""):
    peak = max(r["cl_mean"] for r in records)
    maxima = [i for i, r in enumerate(records) if r["cl_mean"] == peak]
    where = ", ".join(f"{records[i]['angle']}°" for i in maxima)
    lift = f"- The highest sampled mean CL{scope} is {peak:.5f} at {where}."
    i = maxima[0]
    if len(maxima) == 1 and 0 < i < len(records) - 1:
        following = records[i + 1]
        lift += (
            f" It falls to {following['cl_mean']:.5f} at {following['angle']}°."
            " Independent fixed-angle runs only locate the turnover to the sampling resolution."
        )
    else:
        lift += " A tied or endpoint maximum leaves the stall angle unresolved."

    if len(maxima) == 1 and all(
        "cl_first_half" in r and "cl_second_half" in r for r in records
    ):
        for name in ("cl_first_half", "cl_second_half"):
            if any(
                other[name] >= records[i][name]
                for j, other in enumerate(records)
                if j != i
            ):
                lift += " The peak ranking changes or ties between averaging windows."
                break
    return lift


def _wake_report(records, scope=""):
    first = next(
        (i for i, r in enumerate(records) if r["dominant_st"] is not None), None
    )
    if first is None:
        wake = f"- No persistent peak is shared by lift and both wake probes{scope}."
    elif first == 0:
        wake = f"- A shared peak is already present at {records[0]['angle']}°. Its onset could be earlier."
    else:
        row = records[first]
        wake = (
            f"- The first shared persistent peak{scope} occurs at {row['angle']}° "
            f"(St = {row['dominant_st']:.4f}). The preceding case at {records[first - 1]['angle']}° "
            "does not meet that criterion."
        )
    if first is not None and any(
        r["dominant_st"] is None for r in records[first + 1 :]
    ):
        wake += " Detection is not continuous across the higher sampled angles in this window."
    return wake
