"""Checks for paired experimental comparisons and digitisation records."""

import math
from collections import Counter

import numpy as np
import pytest

from airfoil_panel.validation import (
    evaluate_forces,
    evaluate_pressure,
    fit_lift_linear,
    force_metrics,
    interp_panel_cp,
    residual_stats,
)
from examples.validation import (
    DATA,
    WIND,
    attach_reference,
    check_ordinates,
    force_data,
    paired_reference_metrics,
    pressure_data,
    read_rows,
    sensitivity,
)


def test_paired_residuals_and_empty_selection():
    stats = residual_stats(
        [1, 2, 3, 4, np.nan], [0, 1, None, 2, 5], [2, 0, 4, np.inf, 3]
    )
    assert stats == {
        "n": 2,
        "n_total": 5,
        "bias": -0.5,
        "rmse": math.sqrt(2.5),
        "max_abs": 2,
        "worst_at": 1,
    }
    assert residual_stats([0], [None], [1])["rmse"] is None
    with pytest.raises(ValueError):
        residual_stats([0, 1], [1], [2])


def test_fit_in_radians_and_interpolated_roots_only():
    a = np.array([-4, -2, 0, 4])
    assert fit_lift_linear(a, 6.25 * np.deg2rad(a + 1.5)) == pytest.approx((6.25, -1.5))
    assert fit_lift_linear(a, a + 8)[1] is None
    assert fit_lift_linear(a, np.ones(4))[1] is None
    assert fit_lift_linear([0, 1, 1, 2], [0, 1, 1, None]) == (None, None)


def test_interp_stays_on_the_correct_face_after_nose_reversal():
    xm = np.array([0.9, 0.5, 0.1, 0, 0.02, 0.02, 0, 0.1, 0.5, 0.9])
    cp = np.array([0.2, -0.6, -1.4, -1.6, 9.9, 9.9, 1, 0.8, 0, -0.8])
    up = interp_panel_cp(xm, cp, "upper", [0.02, 0.3, -0.05, 0.95])
    assert up[:2] == pytest.approx([-1.56, -1.0])
    assert np.isnan(up[2:]).all()
    assert interp_panel_cp(xm, cp, "lower", [0.02, 0.3]) == pytest.approx([0.96, 0.4])
    with pytest.raises(ValueError):
        interp_panel_cp(xm, cp, "unknown", [0.02])


def test_published_force_tables():
    rows = force_data()
    assert Counter(r["series"] for r in rows) == {
        "ladson80": 17,
        "ladson120": 18,
        "ladson180": 18,
        "tn404": 13,
        "wsu": 12,
    }
    cl = {(r["series"], r["alpha_deg"]): r["cl_exp"] for r in rows}
    assert cl["ladson80", 8.30] == 0.8872
    assert cl["ladson180", 2.00] == 0.2113
    assert cl["tn404", 15.8] == 1.589


def test_xfoil_alignment_requires_matching_key_and_valid_values():
    refs = read_rows(DATA / "xfoil" / "reference.csv")
    rows = force_data()
    assert attach_reference(rows, refs[::-1])[0]["cl_xfoil"] == float(
        refs[0]["cl_xfoil"]
    )
    for edit in (
        {"series": "wsu"},
        {"alpha_deg": 1.234},
        {"section": "NACA2412"},
        {"cl_xfoil": "nan"},
        {"cm_viscous": "0.0"},
    ):
        with pytest.raises(ValueError):
            attach_reference(rows, [{**refs[0], **edit}, *refs[1:]])
    with pytest.raises(ValueError):
        attach_reference(rows, [*refs, refs[0]])


def test_lift_metrics_keep_runs_separate_and_compare_the_same_angles():
    rows = attach_reference(
        evaluate_forces(force_data()), read_rows(DATA / "xfoil" / "reference.csv")
    )
    stats, fits = force_metrics(rows)
    s = next(
        r
        for r in stats
        if (r["series"], r["model"], r["domain"], r["quantity"])
        == ("ladson120", "panel", "low", "cl")
    )
    assert s["n"] == 7
    assert s["rmse"] == pytest.approx(0.04212293, abs=1e-7)
    assert s["worst_at"] == 6.01
    f = next(r for r in fits if r["series"] == "tn404" and r["model"] == "panel")
    assert f["slope_exp_per_rad"] == pytest.approx(5.8780013)
    assert f["delta_alpha_l0_deg"] == pytest.approx(-0.4853602)
    paired = paired_reference_metrics(rows)
    for r in paired:
        assert (r["n"], r["n_total"]) == (
            (10, 12) if r["series"] == "wsu" else (12, 18)
        )
    common = next(
        r
        for r in paired
        if r["series"] == "wsu" and r["model"] == "xfoil" and r["quantity"] == "cl"
    )
    assert common["rmse"] == pytest.approx(0.27277612)


def test_pressure_coverage_and_separation():
    rows, scores = evaluate_pressure(pressure_data())
    assert len(rows) == 187
    missing = [r for r in rows if r["status"] != "matched"]
    assert len(missing) == 6
    assert all(
        r["series"] == "gregory"
        and r["delta_cp"] is None
        and (r["x"] <= 0 or r["x"] >= 1)
        for r in missing
    )
    wsu = [
        r
        for r in scores
        if r["model"] == "panel" and r["series"] == "wsu" and r["side"] == "upper"
    ]
    assert [r["rmse"] for r in wsu] == pytest.approx(
        [0.313571, 0.449119, 1.051247], abs=1e-6
    )
    assert {r["alpha_deg"]: r["x_sep"] for r in rows if r["series"] == "wsu"} == {
        12.4: 0.925,
        14.4: 0.80,
        16.4: 0.40,
    }


def test_pressure_sensitivity_and_ordinate_check():
    checks = sensitivity(pressure_data())
    assert len(checks) == 54
    assert all(r["n"] == 19 for r in checks)
    upper = [r for r in checks if r["side"] == "upper"]
    assert min(r["rmse"] for r in upper if r["alpha_deg"] == 16.4) > max(
        r["rmse"] for r in upper if r["alpha_deg"] < 16.4
    )
    ordinates = check_ordinates()
    assert len(ordinates) == 32
    assert max(abs(r["delta_y"]) for r in ordinates) < 0.0002


def test_wsu_force_marker_calibration():
    for r in read_rows(WIND / "wsu_force.csv"):
        a = (float(r["px_lift_260"]) - 937) / 52.17
        cl = (2018.5 - float(r["py_lift_260"])) / 1044
        cl_m = (float(r["px_moment_260"]) - 1863) / 522
        cm = (1031 - float(r["py_moment_260"])) / 2090
        assert abs(cl - cl_m) < 0.014
        assert (round(a, 1), round(cl, 2), round(cl_m, 2), round(cm, 3)) == tuple(
            float(r[k]) for k in ("alpha_deg", "cl_exp", "cl_for_cm", "cm_c4_exp")
        )


def test_wsu_pressure_marker_calibration():
    baseline = {
        "7b": (796, 1798, 1838, 1801.5),
        "7c": (800, 2063, 1844, 2066),
        "7d": (627, 2138, 1672, 2136),
    }
    for r in read_rows(WIND / "wsu_pressure.csv"):
        x0, y0, x1, y1 = baseline[r["figure"]]
        x = (float(r["px_260"]) - x0) / (x1 - x0)
        assert abs(x - float(r["x_c"])) < 0.006
        cp = (float(r["py_260"]) - y0 - x * (y1 - y0)) / 209.4
        assert round(cp, 2) == float(r["cp_exp"])
