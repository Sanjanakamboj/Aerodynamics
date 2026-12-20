"""Finite-wing (Prandtl lifting-line) engineering-level corrections.

These are classical, linear, attached-flow formulas. They estimate WING-LEVEL
quantities from a 2-D section polar plus a wing planform (span, area, aspect ratio) --
they do not model a complete aircraft (no fuselage/tail/gear/interference/trim drag),
and they do not model stall or separation (the lift-curve-slope/induced-drag formulas
below are only valid pre-stall; see `stall_speed_estimate`'s docstring for how this
module treats CLmax, which is a different, non-linear-theory question).

Terminology note on `e`: `finite_wing_lift_slope` strictly uses a *span efficiency
factor* and `induced_drag_coefficient` strictly uses the *Oswald efficiency factor* --
related but not necessarily numerically identical quantities in rigorous lifting-line
treatments. This module takes a single `e` argument for both, a common simplifying
engineering assumption in preliminary design. That is a deliberate, documented
simplification, not an implementation inconsistency -- both formulas are applied
correctly for the single-`e` model this project uses throughout.
"""

from __future__ import annotations

import numpy as np


def required_CL(weight_N: float, rho: float, V: float, S: float) -> float:
    """Aircraft (whole-wing) lift coefficient needed for level flight at speed V.

    From L = W = 0.5 * rho * V^2 * S * CL, so CL = 2W / (rho V^2 S). This is always an
    aircraft-level quantity by construction -- it says nothing about the spanwise
    distribution of local section c_l (see module docstring / finite_wing_lift_slope).
    """
    return 2.0 * weight_N / (rho * V**2 * S)


def finite_wing_lift_slope(a0_per_rad: float, e: float, AR: float) -> float:
    """Prandtl finite-wing lift-curve-slope correction.

    a = a0 / (1 + a0 / (pi * e * AR))

    a0 is the 2-D (section) lift-curve slope [per radian]; e is span efficiency
    (Oswald factor); AR is aspect ratio. Valid in the linear (pre-stall) regime only.
    """
    return a0_per_rad / (1.0 + a0_per_rad / (np.pi * e * AR))


def induced_drag_coefficient(CL: float, e: float, AR: float) -> float:
    """Classical induced drag: CDi = CL^2 / (pi * e * AR).

    Depends only on CL, span efficiency, and aspect ratio -- NOT on airfoil section.
    Two different airfoils flown at the same CL on the same wing have identical CDi in
    this model; only their profile drag differs.
    """
    return CL**2 / (np.pi * e * AR)


def finite_wing_cruise_L_over_D(CL: float, cd_profile_2d: float, e: float, AR: float) -> float:
    """Wing-level cruise L/D estimate: CL / (cd_profile_2D + CDi).

    cd_profile_2d must be a trustworthy (attached-flow) 2-D XFOIL drag coefficient at
    the same CL. This is a WING-ONLY estimate (profile + induced drag) -- it excludes
    fuselage, tail, landing-gear, interference, trim, and other parasite drag, so it
    should not be called "aircraft L/D" without that caveat attached.
    """
    cdi = induced_drag_coefficient(CL, e, AR)
    cd_total = cd_profile_2d + cdi
    return CL / cd_total, cd_total, cdi


def stall_speed_estimate(weight_N: float, rho: float, S: float, CLmax: float) -> float:
    """Vs = sqrt(2W / (rho S CLmax)).

    CLmax here is whatever the caller supplies -- this function does not know or care
    whether it is a verified wing CLmax or a 2-D section proxy. Callers using a 2-D
    XFOIL near-stall c_l,max as a stand-in for wing CLmax must say so explicitly in any
    reported result (this project's near-stall data-confidence classification, plus the
    fact that real wing CLmax also depends on spanwise loading, taper, twist, local
    Reynolds number, stall progression, and 3-D separation -- none of which this
    function or classical lifting-line theory models).
    """
    return np.sqrt(2.0 * weight_N / (rho * S * CLmax))
