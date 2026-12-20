import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.metrics import (
    cl_max,
    drag_bucket_minimum,
    l_over_d_at_cl,
    lift_curve_slope_per_deg,
    zero_lift_alpha_deg,
)

# A synthetic but physically-shaped polar: linear lift region, camber -> negative
# zero-lift alpha, a drag bucket, then a stall break -- enough to unit-test the
# metrics functions independently of an actual XFOIL run.
ALPHA = [-4, -2, 0, 2, 4, 6, 8, 10, 12]
SLOPE = 0.11  # per-degree, close to thin-airfoil 2*pi/rad
ALPHA0 = -3.0
# Linear lift region through alpha=6 (the fit window used below is [-2, 6]), then the
# curve deliberately falls below the linear trend to simulate stall onset, peaking at
# alpha=10 (CLmax) and dropping at alpha=12.
CL = [SLOPE * (a - ALPHA0) for a in ALPHA[:6]] + [1.10, 1.25, 1.05]
CD = [0.02, 0.015, 0.010, 0.009, 0.010, 0.013, 0.018, 0.03, 0.05]

SAMPLE = pd.DataFrame({"alpha": ALPHA, "CL": CL, "CD": CD})


def test_lift_curve_slope_recovers_synthetic_slope():
    slope = lift_curve_slope_per_deg(SAMPLE, alpha_lo=-2, alpha_hi=6)
    assert slope == pytest.approx(SLOPE, abs=1e-6)


def test_zero_lift_alpha_recovers_synthetic_value():
    a0 = zero_lift_alpha_deg(SAMPLE, alpha_lo=-4, alpha_hi=4)
    assert a0 == pytest.approx(ALPHA0, abs=1e-6)


def test_cl_max_finds_synthetic_stall_point():
    clmax, alpha_at = cl_max(SAMPLE)
    assert clmax == pytest.approx(1.25)
    assert alpha_at == 10


def test_drag_bucket_minimum():
    cdmin, cl_at = drag_bucket_minimum(SAMPLE)
    assert cdmin == pytest.approx(0.009)


def test_l_over_d_at_cl_interpolates():
    # At alpha=0 (CL=SLOPE*3=0.33, CD=0.010) and alpha=2 (CL=0.55, CD=0.009):
    ld = l_over_d_at_cl(SAMPLE, cl_target=0.44)  # roughly midway
    assert ld > 0
    assert ld == pytest.approx(0.44 / 0.0095, rel=0.05)


def test_l_over_d_at_cl_out_of_range_raises():
    with pytest.raises(ValueError):
        l_over_d_at_cl(SAMPLE, cl_target=5.0)


def test_metrics_raise_on_empty_dataframe():
    empty = pd.DataFrame(columns=["alpha", "CL", "CD"])
    with pytest.raises(ValueError):
        cl_max(empty)
    with pytest.raises(ValueError):
        drag_bucket_minimum(empty)
