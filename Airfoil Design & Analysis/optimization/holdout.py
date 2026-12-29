"""Compare two selected sections between the search grid points."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from itertools import pairwise, product
from math import isfinite

from .cst import _screen_cl

PANELS = 240


def extra_conditions(reynolds_grid, lifts):
    """Interleave midpoints on both axes and omit the original 15 conditions."""
    if len(reynolds_grid) != 3 or len(lifts) != 5:
        raise ValueError("Expected three Reynolds numbers and five lift targets")
    if any(isinstance(r, bool) or not isinstance(r, int) or r <= 0 for r in reynolds_grid):
        raise ValueError("Reynolds numbers must be positive integers")
    if any(b - a < 2 for a, b in pairwise(reynolds_grid)):
        raise ValueError("Reynolds numbers must increase with distinct integer midpoints")
    lifts = tuple(map(float, lifts))
    if not all(map(isfinite, lifts)) or any(a >= b for a, b in pairwise(lifts)):
        raise ValueError("Lift targets must be finite and strictly increasing")

    mid_re = [round((a + b) / 2) for a, b in pairwise(reynolds_grid)]
    mid_cl = [round((a + b) / 2, 12) for a, b in pairwise(lifts)]
    if any(not a < mid < b for (a, b), mid in zip(pairwise(lifts), mid_cl, strict=True)):
        raise ValueError("Lift midpoints must be distinct from the search targets")
    return sorted([*product(reynolds_grid, mid_cl), *product(mid_re, (*lifts, *mid_cl))])


def run_holdout(reference, candidate, cfg, runner, reynolds, lifts):
    """Solve each side independently and compare only pairs that satisfy all constraints."""
    conditions = extra_conditions(reynolds, lifts)

    def compare(condition):
        re, cl = condition
        setting = replace(cfg, reynolds=re, target_cl=cl)
        base = _screen_cl(reference, setting, runner, panels=PANELS)
        trial = _screen_cl(candidate, setting, runner, panels=PANELS)
        reduction, outcome = None, "missing"
        if base.feasible and trial.feasible:
            delta = base.cd - trial.cd
            reduction = 100 * delta / base.cd
            if abs(delta) <= 1e-12:
                outcome = "tie"
            else:
                outcome = "candidate_win" if delta > 0 else "baseline_win"
        return {
            "reynolds": re,
            "cl": cl,
            "baseline_cd": base.cd if base.feasible else None,
            "candidate_cd": trial.cd if trial.feasible else None,
            "baseline_cm": base.cm if base.feasible else None,
            "candidate_cm": trial.cm if trial.feasible else None,
            "baseline_reason": base.reason,
            "candidate_reason": trial.reason,
            "reduction_pct": reduction,
            "outcome": outcome,
        }

    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(compare, conditions))
    counts = Counter(row["outcome"] for row in rows)
    return {
        "baseline": reference.name,
        "candidate": candidate.name,
        "panels": PANELS,
        "counts": {
            "total": len(rows),
            "compared": len(rows) - counts["missing"],
            "candidate_wins": counts["candidate_win"],
            "baseline_wins": counts["baseline_win"],
            "ties": counts["tie"],
            "missing": counts["missing"],
        },
        "rows": rows,
    }
