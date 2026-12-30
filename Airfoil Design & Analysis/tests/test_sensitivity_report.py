"""Check physical windows and the distinction between wake and lift evidence."""

import json

import numpy as np
import pandas as pd
import pytest

from sensitivity import ANGLES, GEOM_SHA256, MESH_SHA256, RATES, WINDOWS, case_dir
from sensitivity.__main__ import prepare_case
from sensitivity.report import _window, slice_window, summarize


def _signals(rate, shared=True):
    t = np.arange(1, 72 * rate + 1) / rate
    tw = 24 + 1 / rate + np.arange(1200) / 25
    wave = np.sin(2 * np.pi * tw)
    return pd.DataFrame(
        {
            "time": t,
            "CL": 1 + 0.03 * np.sin(2 * np.pi * t * (1 if shared else 2)),
            "CD": 0.04,
            "Inner_Iter": np.where(t <= 1, 79, 19),
            "max_log_rms_flow": -7,
            "rms[P]": -7,
            "rms[U]": -8,
            "rms[V]": -8,
            "lm_1_log_drop": 0.75,
            "lm_2_log_drop": 1.6,
        }
    ), pd.DataFrame({"time": tw, "near": wave, "far": -wave})


@pytest.mark.parametrize("rate", RATES)
def test_windows(rate):
    f, p = _signals(rate)
    for lo, hi in WINDOWS:
        fw, pw = slice_window(f, p, rate, lo, hi)
        assert len(fw) == (hi - lo) * rate
        assert len(pw) == (hi - lo) * 25
        assert pw.time.iat[0] == pytest.approx(lo + 1 / rate)
        assert fw.time.iat[-1] == pytest.approx(hi)
        np.testing.assert_allclose(fw.time.to_numpy()[:: rate // 25], pw.time)
    p.loc[800, "time"] += 0.001
    with pytest.raises(ValueError, match="time grid"):
        slice_window(f, p, rate, 24, 72)


def test_flow_gate_and_distinct_wake():
    f, p = _signals(50, shared=False)
    wake = _window(f, p, 50, 24, 48)
    assert wake["wake_both_bin"] and wake["dominant_st"] is None
    assert wake["startup_cap_hits"] == 50
    f, p = _signals(50)
    f.loc[1250, "max_log_rms_flow"] = -4
    skipped = _window(f, p, 50, 24, 48)
    assert skipped["withheld"] and not skipped["wake_both_bin"]
    assert skipped["dominant_st"] is None
    shared = _window(f, p, 50, 48, 72)
    assert shared["wake_both_bin"] and shared["dominant_st"] == pytest.approx(1)
    f.loc[2600:2800, "max_log_rms_flow"] = -6
    assert _window(f, p, 50, 48, 72)["withheld"]


def test_summarize_complete_matrix(tmp_path):
    with pytest.raises(FileNotFoundError, match="r100-a13"):
        summarize(tmp_path)
    for rate in RATES:
        f, p = _signals(rate)
        for angle in ANGLES:
            folder = case_dir(tmp_path, rate, angle)
            folder.mkdir()
            steps, start, dt, stride = prepare_case(folder, angle, rate)
            f.to_csv(folder / "forces.csv", index=False)
            p.to_csv(folder / "probes.csv", index=False)
            metrics = {
                "angle": angle,
                "model": "lm",
                "reynolds": 200000,
                "dt": dt,
                "steps": steps,
                "discarded": start,
                "stride": stride,
                "frames": 1200,
                "lm_snapshots": 3,
                "geometry_sha256": GEOM_SHA256,
                "mesh_sha256": MESH_SHA256,
                "cl_mean": 1,
                "cd_mean": 0.04,
                "cl_std": 0.03 / np.sqrt(2),
                "near_std": 1 / np.sqrt(2),
                "far_std": 1 / np.sqrt(2),
            }
            (folder / "metrics.json").write_text(json.dumps(metrics))
    table = summarize(tmp_path)
    assert len(table) == 54 and table.wake_both_bin.all()
    assert table.dominant_st.notna().all()
    report = tmp_path / "report"
    assert len(pd.read_csv(report / "repeatability.csv")) == 6
    assert "stall unresolved" in (report / "summary.md").read_text()
    (case_dir(tmp_path, 50, 11.75) / "mesh.su2").write_bytes(b"wrong grid")
    with pytest.raises(ValueError, match="configuration"):
        summarize(tmp_path)
