"""Optimize CST coefficients with direct lift solves and verify using independent polar sweeps."""

from dataclasses import asdict, replace
from pathlib import Path
from subprocess import TimeoutExpired
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

from aerodynamic_analysis import PolarRequest, run_polar
from geometry_generator.cst import (
    build_cst_design,
    check_cst_constraints,
    cst_param_bounds,
    fit_cst_seed,
)

from .reporting import write_results
from .search import Design, PolarMetrics, _simulate

# Exact winner of Actions run 52540455321. Always evaluate the original section,
# independent of the quality of its Bernstein fit.
DE216 = Design(0.04102177925715762, 0.32303739066333453, 0.12013711416821848, "DE 216")
POPULATION = 32
CL_TOL = 0.000051  # XFOIL records Cl to four decimal places.


def _screen_polar(design, cfg, runner, *, panels=160, **targets):
    with TemporaryDirectory(prefix="cst-") as tmp:
        path = Path(tmp) / "section.dat"
        design.geometry().export_dat(path)
        req = PolarRequest(str(path), cfg.reynolds, cfg.mach, n_panels=panels, max_iter=150)
        return runner(req, timeout=20, **targets)


def _cl_metric(row, cfg):
    alpha, cl, cd, cm = map(float, row)
    if not np.isfinite([alpha, cl, cd, cm]).all() or cd <= 0 or abs(cl - cfg.target_cl) > CL_TOL:
        return PolarMetrics("invalid_cl_solution")
    if not -4 <= alpha <= 9:
        return PolarMetrics("outside_sweep")
    reason = "cm_limit" if abs(cm) > cfg.max_abs_cm else ""
    return PolarMetrics(reason, alpha, cd, cm, True)


def _screen_cl(design, cfg, runner, *, panels=160):
    """Use a fresh solver for an isolated lift target."""
    try:
        df = _screen_polar(design, cfg, runner, panels=panels, target_cl=cfg.target_cl)
        if df is None or len(df) != 1:
            return PolarMetrics("no_cl_solution")
        return _cl_metric(df.iloc[0][["alpha", "CL", "CD", "CM"]], cfg)
    except TimeoutExpired:
        return PolarMetrics("timeout")
    except (RuntimeError, ValueError, TypeError, KeyError, StopIteration):
        return PolarMetrics("solver_error")


def _screen_lifts(design, cfg, runner, lifts):
    """Screen five points in one process and retry ambiguous or failed points in isolation."""
    lifts = tuple(map(float, lifts))
    if len(lifts) != 5 or not np.isfinite(lifts).all() or min(np.diff(sorted(lifts))) <= 2 * CL_TOL:
        raise ValueError("Expected five distinct, finite lift targets")
    configs = [replace(cfg, target_cl=cl) for cl in lifts]
    if runner is not run_polar:
        return [_screen_cl(design, c, runner) for c in configs]

    try:
        df = _screen_polar(design, cfg, runner, target_cls=lifts)
        if df is None or len(df) > len(lifts):
            raise ValueError("Unexpected polar length")
        rows = df[["alpha", "CL", "CD", "CM"]].to_numpy(dtype=float)
    except (TimeoutExpired, RuntimeError, ValueError, TypeError, KeyError, StopIteration):
        return [_screen_cl(design, c, runner) for c in configs]

    scores = []
    for c in configs:
        matches = rows[np.abs(rows[:, 1] - c.target_cl) <= CL_TOL]
        score = _cl_metric(matches[0], c) if len(matches) == 1 else None
        if score is None or score.reason == "invalid_cl_solution":
            score = _screen_cl(design, c, runner)
        scores.append(score)
    return scores


def _initial_population(seed, bounds, rng):
    """Include the thickness-constrained fit and explore both local and wider variations."""
    lo, hi = np.array(bounds).T
    center = np.zeros_like(lo)
    center[0] = np.clip(seed.ref_t, lo[0], hi[0])
    pop = rng.uniform(lo, hi, size=(POPULATION, len(bounds)))
    pop[0] = center
    local = pop[1 : POPULATION // 2]
    local[:] = np.clip(center + rng.normal(size=local.shape) * 0.12 * (hi - lo), lo, hi)
    return pop


def _shortlist(rows, score="cd", separation=0.01, limit=8):
    """Keep the leading shape from each distinct region of coefficient space."""
    selected = []
    for row in sorted((r for r in rows if r["feasible"]), key=lambda r: r[score]):
        params = np.array(row["params"])
        if all(np.linalg.norm(params - prior) >= separation for prior in selected):
            selected.append(params)
            yield row
            if len(selected) == limit:
                break


def run_cst_optimization(cfg, out, runner):
    baseline = DE216.geometry()
    seed = fit_cst_seed(baseline)
    bounds = cst_param_bounds(cfg.t_min, cfg.t_max)
    rng = np.random.default_rng(cfg.seed)
    initial = _initial_population(seed, bounds, rng)
    history = []

    def objective(vec):
        name = f"CST {len(history) + 1}"
        design = build_cst_design(seed, vec, name)
        valid, reason, metrics = check_cst_constraints(design, cfg.t_min, cfg.t_max)
        score = _screen_cl(design, cfg, runner) if valid else PolarMetrics(reason)
        history.append(
            {
                "name": name,
                "stage": "cst",
                "generation": len(history) // POPULATION,
                "params": vec.tolist(),
                "feasible": score.feasible,
                **asdict(score),
                **metrics,
            }
        )
        if score.feasible:
            return score.cd
        if score.reason == "cm_limit":
            return 1.0 + abs(score.cm) - cfg.max_abs_cm
        return np.inf

    result = differential_evolution(
        objective,
        bounds,
        init=initial,
        rng=rng,
        maxiter=cfg.de_maxiter,
        polish=False,
        tol=0.001,
        disp=True,
    )
    print(f"CST search. {result.nfev} evaluations. {result.message}", flush=True)
    checks = []
    polars = {}
    designs = {}

    def verify(design, origin, screening=None):
        primary, polar = _simulate(design, cfg, runner, step=0.25, panels=200)
        refined, fine_polar = _simulate(design, cfg, runner, step=0.1, panels=240)
        foil = design.geometry()
        if origin == "baseline":
            m, p, t = DE216[:3]
        else:
            _, _, geom = check_cst_constraints(design, cfg.t_min, cfg.t_max)
            m, p, t = geom["c_max"], geom["x_c"], geom["t_max"]
        row = {
            "stage": "verify",
            "origin": origin,
            "name": foil.name,
            "m": m,
            "p": p,
            "t": t,
            "target_cl": cfg.target_cl,
            "panels": 200,
            "alpha_step": 0.25,
            **asdict(primary),
            "refined_panels": 240,
            "refined_alpha_step": 0.1,
            "refined_cd": refined.cd,
            "refined_cm": refined.cm,
            "refined_alpha": refined.alpha,
            "feasible": primary.feasible and refined.feasible,
            "reason": primary.reason or (f"refined_{refined.reason}" if refined.reason else ""),
            "screening_cd": screening,
        }
        if origin != "baseline":
            row["cst"] = foil.meta
        checks.append(row)
        polars[foil.name] = polar, fine_polar
        designs[foil.name] = foil
        return row

    # The fit can change aerodynamics. Record its performance separately.
    reference = verify(DE216, "baseline")
    fitted = None
    if history[0]["feasible"]:
        fitted = verify(build_cst_design(seed, initial[0], "CST 1"), "fit", history[0]["cd"])
    verified = [fitted] if fitted and fitted["feasible"] else []
    for row in _shortlist(history):
        if row["name"] == "CST 1":
            continue
        design = build_cst_design(seed, np.array(row["params"]), row["name"])
        check = verify(design, "cst", row["cd"])
        if check["feasible"]:
            verified.append(check)
        if len(verified) >= 6:
            break

    # Rank by the worse of the two drag estimates. Never substitute an
    # unverified baseline when the CST search produces no usable candidate.
    def ranking_drag(row):
        return max(row["cd"], row["refined_cd"])

    verified.sort(key=ranking_drag)
    best = verified[0] if verified else None
    winner = best
    if (
        best
        and reference["feasible"]
        and cfg.t_min <= reference["t"] <= cfg.t_max
        and ranking_drag(reference) <= ranking_drag(best)
    ):
        winner = reference

    reduction = refined_reduction = None
    if winner and reference["feasible"]:
        reduction = 100 * (1 - winner["cd"] / reference["cd"])
        refined_reduction = 100 * (1 - winner["refined_cd"] / reference["refined_cd"])
    summary = {
        "config": asdict(cfg),
        "baseline": reference,
        "winner": winner,
        "verified_finalists": verified,
        "drag_reduction_pct": reduction,
        "refined_drag_reduction_pct": refined_reduction,
        "fit": {"rms_error": seed.rms_error, "max_error": seed.max_error, "verified": fitted},
        "evolution": {
            "generations": result.nit,
            "evaluations": result.nfev,
            "converged": bool(result.success and result.fun < 1.0),
            "message": str(result.message),
            "population": POPULATION,
            "start": initial[0].tolist(),
        },
        "counts": {
            "total": len(history) + len(checks),
            "feasible_cst": sum(r["feasible"] for r in history),
            "errors": sum(
                r["reason"] in {"timeout", "solver_error", "no_cl_solution"} for r in history
            ),
        },
    }
    for label, row in (("baseline", reference), ("best", winner)):
        if row and polars[row["name"]][1] is not None:
            polars[row["name"]][1].to_csv(out / f"{label}_refined_polar.csv", index=False)
    if best:
        designs[best["name"]].export_dat(out / "best_cst.dat")
    write_results(
        out,
        summary,
        pd.DataFrame(history + checks),
        baseline,
        polars[DE216.name][0],
        designs[winner["name"]] if winner else None,
        polars[winner["name"]][0] if winner else None,
    )
    return summary
