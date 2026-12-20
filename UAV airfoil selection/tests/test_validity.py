import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.validity import classify_dataset, classify_polar

# Synthetic polar: clean linear region, gradual departure, peak at alpha=12, then decline.
ALPHA = [-4, -2, 0, 2, 4, 6, 8, 9, 10, 11, 12, 13, 14, 16]
SLOPE = 0.11
ALPHA0 = -2.0
LINEAR = [SLOPE * (a - ALPHA0) for a in ALPHA]
# Depart from linear starting at alpha=9 (small), grow toward the peak at alpha=12, then fall.
CL = LINEAR[:7] + [1.15, 1.22, 1.28, 1.32, 1.30, 1.20, 0.95]
CD = [0.02, 0.015, 0.010, 0.009, 0.010, 0.012, 0.015, 0.017, 0.02, 0.025, 0.03, 0.045, 0.06, 0.09]
SAMPLE = pd.DataFrame({"alpha": ALPHA, "CL": CL, "CD": CD})


def test_classify_polar_finds_clmax_and_bands():
    out = classify_polar(SAMPLE)
    idx_clmax = out["CL"].idxmax()
    assert out.loc[idx_clmax, "alpha"] == 12
    # Everything after CLmax is post_stall.
    post = out[out["alpha"] > 12]
    assert (post["validity"] == 3).all()
    assert (post["validity_label"] == "post_stall").all()
    # Well below the departure region, points are attached.
    attached_region = out[out["alpha"] <= 4]
    assert (attached_region["validity"] == 1).all()


def test_classify_polar_monotonic_bands():
    """validity should be non-decreasing as alpha increases (1 -> 2 -> 3, never back down)."""
    out = classify_polar(SAMPLE)
    vals = out.sort_values("alpha")["validity"].to_numpy()
    assert (pd.Series(vals).diff().dropna() >= 0).all()


def test_classify_polar_clmax_point_is_near_stall_not_attached():
    out = classify_polar(SAMPLE)
    idx_clmax = out["CL"].idxmax()
    assert out.loc[idx_clmax, "validity"] == 2  # the peak itself is "near-stall", not "attached"


def test_classify_polar_small_dataset_defaults_to_attached():
    tiny = pd.DataFrame({"alpha": [0, 2, 4], "CL": [0.2, 0.4, 0.6], "CD": [0.01, 0.011, 0.012]})
    out = classify_polar(tiny)
    assert (out["validity"] == 1).all()


def test_classify_dataset_groups_by_airfoil_and_reynolds():
    two_cases = pd.concat([
        SAMPLE.assign(airfoil="foo", reynolds=1e5),
        SAMPLE.assign(airfoil="bar", reynolds=2e5),
    ], ignore_index=True)
    out = classify_dataset(two_cases)
    assert set(out["airfoil"].unique()) == {"foo", "bar"}
    assert len(out) == len(two_cases)
    assert "validity" in out.columns
