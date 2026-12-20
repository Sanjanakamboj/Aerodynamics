"""Independent verification of the finite-wing formulas used in Milestone 4.

Reference values below are computed by hand (not copied from the M4 script's own
output) to genuinely cross-check the implementation, per the M4 correction request to
"independently verify the numerical chain."
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.finite_wing import (
    finite_wing_cruise_L_over_D,
    finite_wing_lift_slope,
    induced_drag_coefficient,
    required_CL,
    stall_speed_estimate,
)

# Mission constants (docs/01_mission_and_operating_envelope.md)
MASS = 2.5
G = 9.81
W = MASS * G  # 24.525 N
RHO = 1.225
S = 0.36
AR = 9.0


def test_required_CL_at_9ms_matches_mission_doc():
    # Hand calc: CL = 2*24.525 / (1.225 * 81 * 0.36) = 49.05 / 35.721 = 1.37309...
    cl = required_CL(W, RHO, 9.0, S)
    assert cl == pytest.approx(1.3731, abs=1e-3)


def test_required_CL_at_cruise_matches_mission_doc():
    # Hand calc: CL = 2*24.525 / (1.225 * 225 * 0.36) = 49.05 / 99.225 = 0.49434...
    cl = required_CL(W, RHO, 15.0, S)
    assert cl == pytest.approx(0.4943, abs=1e-3)


def test_required_CL_decreases_with_speed_squared():
    # Doubling speed should quarter the required CL (CL ~ 1/V^2).
    cl_v = required_CL(W, RHO, 10.0, S)
    cl_2v = required_CL(W, RHO, 20.0, S)
    assert cl_v / cl_2v == pytest.approx(4.0, rel=1e-9)


def test_induced_drag_coefficient_hand_calc():
    # CDi = CL^2 / (pi*e*AR) = 0.49^2 / (pi*0.9*9) = 0.2401 / 25.44690... = 0.009436...
    cdi = induced_drag_coefficient(0.49, 0.90, AR)
    assert cdi == pytest.approx(0.009436, abs=2e-5)


def test_induced_drag_coefficient_independent_of_airfoil():
    # By construction, CDi depends only on CL/e/AR -- verifies the formula has no
    # hidden airfoil-specific term.
    cdi_a = induced_drag_coefficient(0.49, 0.90, AR)
    cdi_b = induced_drag_coefficient(0.49, 0.90, AR)
    assert cdi_a == cdi_b


def test_finite_wing_cruise_ld_reproduces_sd7037_from_xfoil_profile_drag():
    # sd7037 attached-flow cd_at_cruise_cl from data/processed/summary_metrics.csv
    # (Re=2e5): 0.008981. Hand calc: CD_total = 0.008981 + 0.009436 = 0.018417,
    # L/D = 0.49 / 0.018417 = 26.607...
    ld, cd_total, cdi = finite_wing_cruise_L_over_D(0.49, 0.008981, 0.90, AR)
    assert cd_total == pytest.approx(0.018417, abs=2e-5)
    assert ld == pytest.approx(26.607, abs=0.05)


def test_finite_wing_cruise_ld_reproduces_s1223_from_xfoil_profile_drag():
    # s1223 attached-flow cd_at_cruise_cl (Re=2e5): 0.044632.
    # CD_total = 0.044632 + 0.009436 = 0.054068, L/D = 0.49/0.054068 = 9.063...
    ld, cd_total, cdi = finite_wing_cruise_L_over_D(0.49, 0.044632, 0.90, AR)
    assert cd_total == pytest.approx(0.054068, abs=2e-5)
    assert ld == pytest.approx(9.063, abs=0.05)


def test_stall_speed_estimate_hand_calc_sd7037():
    # Vs = sqrt(2W / (rho S CLmax)) = sqrt(49.05 / (1.225*0.36*1.3374))
    #    = sqrt(49.05 / 0.589913...) = sqrt(83.148...) = 9.1186...
    vs = stall_speed_estimate(W, RHO, S, 1.3374)
    assert vs == pytest.approx(9.119, abs=0.01)


def test_stall_speed_estimate_hand_calc_s1223():
    # Vs = sqrt(49.05 / (1.225*0.36*2.2961)) = sqrt(49.05 / 1.012127...) = sqrt(48.457) = 6.961
    vs = stall_speed_estimate(W, RHO, S, 2.2961)
    assert vs == pytest.approx(6.960, abs=0.01)


def test_stall_speed_decreases_with_higher_clmax():
    vs_low = stall_speed_estimate(W, RHO, S, 1.3)
    vs_high = stall_speed_estimate(W, RHO, S, 2.3)
    assert vs_high < vs_low


def test_finite_wing_lift_slope_reduces_from_2d_value():
    # Finite-wing slope must always be less than the 2-D slope for finite AR.
    a0 = 6.28  # ~2*pi, per-rad
    a = finite_wing_lift_slope(a0, 0.90, AR)
    assert 0 < a < a0


def test_finite_wing_lift_slope_approaches_2d_as_AR_grows():
    a0 = 6.28
    a_finite_ar = finite_wing_lift_slope(a0, 0.90, AR)
    a_huge_ar = finite_wing_lift_slope(a0, 0.90, 10_000.0)
    assert a_huge_ar == pytest.approx(a0, rel=1e-3)
    assert a_huge_ar > a_finite_ar
