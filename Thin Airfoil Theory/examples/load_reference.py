"""Infer section moments at matched lift from the Phase 4 tunnel runs."""

from itertools import pairwise
from math import cos, isfinite, radians, sin

from airfoil_panel.validation import LOW_ALPHA_MAX, group_rows
from airfoil_panel.validity import MIN_NORMAL


def _matches(run, target):
    """Find every crossing, counting a sampled target only once."""
    low = []
    for r in run:
        if not isfinite(r["alpha_deg"]):
            raise ValueError("Nonfinite tunnel angle.")
        if abs(r["alpha_deg"]) <= LOW_ALPHA_MAX:
            if not isfinite(r["cl_exp"]) or not isfinite(r["cm_exp"]):
                raise ValueError("Missing or nonfinite tunnel loads.")
            if r["cd_exp"] is not None and not isfinite(r["cd_exp"]):
                raise ValueError("Nonfinite tunnel drag.")
            low.append(r)
    low.sort(key=lambda r: r["alpha_deg"])
    matches = [(r, r) for r in low if r["cl_exp"] == target]
    # Ladson has a small reversal around zero incidence. Sorting by lift
    # would splice non-adjacent angles and hide ambiguous crossings.
    for a, b in pairwise(low):
        if a["alpha_deg"] == b["alpha_deg"]:
            raise ValueError("Duplicate angle in tunnel run.")
        if min(a["cl_exp"], b["cl_exp"]) < target < max(a["cl_exp"], b["cl_exp"]):
            matches.append((a, b))
    return matches


def _lerp(start, end, fraction):
    if start is None or end is None:
        return None
    return start + fraction * (end - start)


def interpolate_phase4_rows(rows, target_cl=0.6):
    """Interpolate the Phase 4 force_data() at one lift on the low-angle branch.

    The bracket is ordered by angle. Repeated bounds denote an exact sample.
    Both moments use chord-line axes with nose up positive. If drag is missing
    the reported moments and pressure centre use only the lift projection.
    """
    if not isfinite(target_cl):
        raise ValueError("Target lift must be finite.")
    out = []
    keys = ("series", "section", "re", "mach")
    for conditions, run in group_rows(rows, *keys).items():
        matches = _matches(run, target_cl)
        result = {
            **dict(zip(keys, conditions, strict=True)),
            "cl_target": target_cl,
            "status": "ambiguous" if matches else "unbracketed",
            "alpha_lo_deg": None,
            "alpha_hi_deg": None,
            "cl_lo": None,
            "cl_hi": None,
            "alpha_deg": None,
            "cm_c4_exp": None,
            "cd_exp": None,
            "cn_full": None,
            "cn_lift_only": None,
            "cn_mode": None,
            "cn_used": None,
            "x_cp": None,
            "cm30": None,
            "cm35": None,
            "provenance": "wsu_force.csv (digitised)"
            if conditions[0] == "wsu"
            else "forces.csv (tabulated)",
        }
        out.append(result)
        if len(matches) != 1:
            continue

        a, b = matches[0]
        fraction = (
            0 if a is b else (target_cl - a["cl_exp"]) / (b["cl_exp"] - a["cl_exp"])
        )

        angle = _lerp(a["alpha_deg"], b["alpha_deg"], fraction)
        cm = _lerp(a["cm_exp"], b["cm_exp"], fraction)
        cd = _lerp(a["cd_exp"], b["cd_exp"], fraction)
        cn_lift = target_cl * cos(radians(angle))
        cn_full = None if cd is None else cn_lift + cd * sin(radians(angle))
        cn = cn_lift if cn_full is None else cn_full
        result.update(
            status="exact" if a is b else "bracketed",
            alpha_lo_deg=a["alpha_deg"],
            alpha_hi_deg=b["alpha_deg"],
            cl_lo=a["cl_exp"],
            cl_hi=b["cl_exp"],
            alpha_deg=angle,
            cm_c4_exp=cm,
            cd_exp=cd,
            cn_full=cn_full,
            cn_lift_only=cn_lift,
            cn_mode="lift_only_missing_cd" if cd is None else "lift_and_drag",
            cn_used=cn,
            x_cp=0.25 - cm / cn if abs(cn) >= MIN_NORMAL else None,
            cm30=cm + 0.05 * cn,
            cm35=cm + 0.10 * cn,
        )
    return out
