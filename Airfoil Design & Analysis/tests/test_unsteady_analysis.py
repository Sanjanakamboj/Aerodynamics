"""Validate the physical time series and exercise the frequency screens."""

import json

import numpy as np
import pandas as pd
import pytest

from unsteady.analysis import analyze, parse_history


def history_file(tmp_path, steps, bad_value=None):
    path = tmp_path / "history.csv"
    with path.open("w") as stream:
        stream.write(
            '"Time_Iter","Outer_Iter","Inner_Iter",  "CL"   , "CD" , "CMz", '
            '"rms[P]" , "rms[U]" , "rms[V]"\n'
        )
        for i, (time, inner) in enumerate(steps):
            cl = bad_value if bad_value and i == 0 else 0.1 * i
            stream.write(f"{time},0,{inner},{cl},0.03,-0.01,-7,-6,-8\n")
    return path


def test_last_inner_with_variable_iteration_counts(tmp_path):
    path = history_file(tmp_path, [(0, 0), (0, 1), (1, 0), (1, 1), (1, 2)])
    hist = parse_history(path, dt=0.02, steps=2)
    assert list(hist.Inner_Iter) == [1, 2]
    assert hist.time.tolist() == pytest.approx([0.02, 0.04])
    assert hist.CL.tolist() == pytest.approx([0.1, 0.4])
    assert hist.max_log_rms_flow.tolist() == [-6, -6]


@pytest.mark.parametrize(
    "steps",
    [
        [(0, 0)],
        [(0, 0), (2, 0)],
        [(1, 0), (0, 0)],
        [(0, 0), (0, 2), (1, 0)],
        [(0, 0), (1, 0), (1, 0)],
        [(0, 0), (1, 1)],
        [(0, 0), (1, 0), (0, 0)],
    ],
)
def test_rejects_discontinuous_steps(tmp_path, steps):
    with pytest.raises(ValueError):
        parse_history(history_file(tmp_path, steps), 0.02, 2)


@pytest.mark.parametrize("bad", ["NaN", "-inf", "invalid"])
def test_rejects_corrupt_inner_iterate(tmp_path, bad):
    path = history_file(tmp_path, [(0, 0), (0, 1)], bad)
    with pytest.raises(ValueError):
        parse_history(path, 0.02, 1)


def signals(freq=0.5):
    time = 8 + np.arange(800) * 0.02
    phase = 2 * np.pi * freq * time
    history = pd.DataFrame({"time": time, "CL": 1 + 0.1 * np.sin(phase), "CD": 0.02})
    wake = pd.DataFrame(
        {
            "time": time[::2],
            "near": 0.07 * np.sin(phase[::2] - 0.3),
            "far": 0.03 * np.sin(phase[::2] - 0.8),
        }
    )
    return history, wake


def test_matched_signals_and_amplitudes():
    history, wake = signals()
    metrics, spectrum = analyze(history, wake)
    json.dumps(metrics, allow_nan=False)
    assert metrics["dominant_st"] == pytest.approx(0.5)
    assert metrics["cl_mean"] == pytest.approx(1)
    assert metrics["cl_std"] == pytest.approx(0.1 / np.sqrt(2))
    assert metrics["cl_peak_amplitude"] == pytest.approx(0.1, abs=2e-4)
    assert metrics["far_peak_amplitude"] == pytest.approx(0.03, abs=2e-4)
    assert metrics["near_bin_width"] == pytest.approx(1 / 16)
    assert spectrum.groupby("signal").size().to_dict() == {
        "cl": 400,
        "near": 200,
        "far": 200,
    }


@pytest.mark.parametrize("freq", [0, 0.125, 5.0])
def test_no_shared_peak_for_flat_too_slow_or_undersampled_signals(freq):
    metrics, _ = analyze(*signals(freq))
    assert metrics["dominant_st"] is None
    json.dumps(metrics, allow_nan=False)


@pytest.mark.parametrize("scenario", ["decay", "drift", "noise", "tiny", "mismatch"])
def test_rejects_inconsistent_signal(scenario):
    history, wake = signals()
    t = wake.time - wake.time.iloc[0]
    if scenario == "decay":
        wake["far"] *= np.exp(-t / 3)
    elif scenario == "drift":
        wake["far"] = 0.002 * t
    elif scenario == "noise":
        wake["far"] = np.random.default_rng(42).normal(0, 0.04, size=len(t))
    elif scenario == "tiny":
        wake["far"] *= 1e-5
    else:
        wake["far"] = np.sin(2 * np.pi * 0.75 * t)
    metrics, _ = analyze(history, wake)
    assert metrics["dominant_st"] is None


def test_rejects_bad_time_grid():
    history, wake = signals()
    with pytest.raises(ValueError, match="uniform"):
        analyze(history, wake.drop(index=2))
    with pytest.raises(ValueError, match="Mismatched"):
        analyze(history, wake.iloc[80:])
    with pytest.raises(ValueError, match="Mismatched"):
        analyze(history, wake.assign(time=wake.time + 0.01))


def test_transition_residuals_are_separate_from_flow(tmp_path):
    path = history_file(tmp_path, [(0, 0), (0, 1), (1, 0), (1, 1)])
    with pytest.raises(ValueError, match="Missing"):
        parse_history(path, 0.02, 2, model="lm")
    rows = pd.read_csv(path, skipinitialspace=True)
    rows.columns = rows.columns.str.strip()
    rows["rms[LM_1]"] = [-1, -3, -2, -3]
    rows["rms[LM_2]"] = [2, -1, 1, -2]
    rows.to_csv(path, index=False)
    with pytest.raises(ValueError, match="Unexpected"):
        parse_history(path, 0.02, 2)
    hist = parse_history(path, 0.02, 2, model="lm")
    assert list(hist.max_log_rms_flow) == [-6, -6]
    assert list(hist.lm_1_log_drop) == [2, 1]
    assert list(hist.lm_2_log_drop) == [3, 3]
