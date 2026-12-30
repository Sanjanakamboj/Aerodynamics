"""Checks for matching measured loads on the original angle grid."""

import pytest

from examples.load_reference import interpolate_phase4_rows
from examples.validation import force_data


def test_phase4_matched_lift_and_moment_transfer():
    rows = interpolate_phase4_rows(force_data())
    assert len(rows) == 5
    indexed = {r["series"]: r for r in rows}
    assert {r["status"] for r in rows} == {"exact", "bracketed"}
    for r in rows:
        assert r["cl_target"] == 0.6
        assert r["cm30"] == pytest.approx((0.30 - r["x_cp"]) * r["cn_used"])
        assert r["cm35"] - r["cm30"] == pytest.approx(0.05 * r["cn_used"])

    ladson = indexed["ladson120"]
    assert (ladson["alpha_lo_deg"], ladson["alpha_hi_deg"]) == (4.11, 6.01)
    assert (ladson["cl_lo"], ladson["cl_hi"]) == (0.4397, 0.6487)
    assert ladson["alpha_deg"] == pytest.approx(5.56727273)
    assert ladson["cd_exp"] == pytest.approx(0.00850622)
    assert ladson["cn_full"] == pytest.approx(0.59799501)
    assert ladson["cm30"] == pytest.approx(0.03083664)
    assert ladson["cm35"] == pytest.approx(0.06073639)
    assert indexed["tn404"]["mach"] is None
    assert indexed["tn404"]["cm30"] == pytest.approx(-0.0090423975)

    wsu = indexed["wsu"]
    assert wsu["status"] == "exact"
    assert wsu["alpha_lo_deg"] == wsu["alpha_hi_deg"] == wsu["alpha_deg"] == 4.2
    assert wsu["cn_full"] is wsu["cd_exp"] is None
    assert wsu["cn_mode"] == "lift_only_missing_cd"
    assert wsu["cn_lift_only"] == wsu["cn_used"]
    assert wsu["cm35"] == pytest.approx(0.01583887)


def test_multiple_crossings_are_flagged_even_with_exact_sample():
    # The two measured near-zero angles have a slight reversal in lift.
    run = [r for r in force_data() if r["series"] == "ladson120"]
    for target in (-0.0121, -0.0120):
        (row,) = interpolate_phase4_rows(run[::-1], target)
        assert row["status"] == "ambiguous"
        assert row["cm30"] is row["alpha_deg"] is None
    (row,) = interpolate_phase4_rows(run, 0.0)
    assert row["status"] == "bracketed"
    assert row["x_cp"] is None


def test_no_extrapolation_or_cross_condition_interpolation():
    ref = force_data()[0]
    a = {**ref, "alpha_deg": 3, "cl_exp": 0.3}
    b = {**ref, "alpha_deg": 6.5, "cl_exp": 0.7, "cd_exp": None}
    (good,) = interpolate_phase4_rows([b, a])
    assert good["status"] == "bracketed"
    assert good["cn_full"] is None
    for angle in (-6.51, 6.51):
        (outside,) = interpolate_phase4_rows([a, {**b, "alpha_deg": angle}])
        assert outside["status"] == "unbracketed"
        assert outside["cm35"] is None
    separate = interpolate_phase4_rows([a, {**b, "re": 123456}])
    assert len(separate) == 2
    assert all(r["status"] == "unbracketed" for r in separate)


def test_invalid_target_and_duplicate_angle():
    ref = force_data()[0]
    with pytest.raises(ValueError, match="finite"):
        interpolate_phase4_rows([ref], float("nan"))
    with pytest.raises(ValueError, match="Duplicate"):
        interpolate_phase4_rows([ref, ref])
