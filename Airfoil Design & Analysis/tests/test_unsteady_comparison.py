"""Test matched comparisons against the archived SST quarter-degree sweep."""

import numpy as np
import pandas as pd
import pytest

from unsteady import QUARTER_ANGLES
from unsteady.analysis import UNRELIABLE
from unsteady.comparison import BASELINE, MATCH, compare_quarter


@pytest.fixture
def records():
    # Synthetic changes to the pinned reference preserve its time and mesh settings.
    data = pd.read_csv(BASELINE, float_precision="round_trip")
    data["model"] = "lm"
    data["mesh_sha256"] = "new-ordering"
    return data.to_dict("records")


def test_pair_and_report(tmp_path, records):
    records[1]["cl_mean"] += 0.2
    records[2]["dominant_st"] = 0.5
    records[-1]["dominant_st"] = 0.75
    lines = compare_quarter(tmp_path, records[::-1])
    paired = pd.read_csv(tmp_path / "sst-vs-lm.csv").set_index("angle")
    assert tuple(paired.index) == QUARTER_ANGLES
    assert paired.reliable.all()
    assert paired.loc[13.25, "delta_cl_mean"] == pytest.approx(0.2)
    assert np.isnan(paired.loc[13.5, "delta_dominant_st"])
    assert paired.loc[17, "delta_dominant_st"] == pytest.approx(0.125)
    assert any("13.75°" in s and "17°" in s for s in lines)
    assert any("13.25°" in s and "13.5°" in s and "intermittent" in s for s in lines)


def test_unresolved_onsets(tmp_path, records):
    records[0]["cl_mean"] = 1.8
    for r in records:
        r["dominant_st"] = None
    report = " ".join(compare_quarter(tmp_path, records))
    assert "stall unresolved" in report and "None resolved" in report
    records[0]["dominant_st"] = 0.6
    assert "possibly earlier" in " ".join(compare_quarter(tmp_path, records))
    records[0]["dominant_st"] = None
    records[-5]["dominant_st"] = 0.6
    assert "after the sampling gap" in " ".join(compare_quarter(tmp_path, records))


@pytest.mark.parametrize(
    "field,value",
    [
        ("fraction_meeting_target", 0.89),
        ("max_log_rms_flow", -4.9),
        ("diagnosis", UNRELIABLE),
    ],
)
def test_unreliable_cases(tmp_path, records, field, value):
    records[-1][field] = value
    assert "Withheld" in " ".join(compare_quarter(tmp_path, records))
    paired = pd.read_csv(tmp_path / "sst-vs-lm.csv").set_index("angle")
    assert not paired.loc[17, "lm_reliable"]
    assert paired.filter(like="delta_").loc[17].isna().all()
    assert paired.loc[16, "delta_cl_std"] == 0


@pytest.mark.parametrize(
    "field,value",
    [
        *((key, 999) for key in MATCH),
        ("angle", 13.25),
        ("angle", 13.1),
        ("model", "sst"),
        ("cl_mean", np.nan),
        ("dominant_st", -1),
        ("cd_mean", np.inf),
    ],
)
def test_reject_invalid_pairs(tmp_path, records, field, value):
    records[0][field] = value
    with pytest.raises(ValueError):
        compare_quarter(tmp_path, records)


def test_reject_incomplete_sweep(tmp_path, records):
    with pytest.raises(ValueError):
        compare_quarter(tmp_path, records[:-1])
