"""Optimize one CST section for five lift coefficients relative to CST 638."""

import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, replace
from math import isfinite

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

from geometry_generator.cst import (
    CSTDesign,
    CSTSeed,
    build_cst_design,
    check_cst_constraints,
    cst_param_bounds,
)

from .cst import POPULATION, _initial_population, _screen_cl, _shortlist
from .multipoint_report import write_report
from .search import _simulate, evaluate_polar

# GitHub Actions 52543704255, winner.cst. Refitting the rounded DAT changes the nose.
CST638 = CSTDesign(
    name="CST 638",
    au=np.array(
        [
            0.18203202527003487,
            0.23753503810610915,
            0.21205892963246653,
            0.19058215798704525,
            0.27966697593969686,
            0.25497027934739125,
        ]
    ),
    al=np.array(
        [
            -0.18203202527003487,
            -0.11441028843497858,
            -0.05879944228515703,
            -0.03666008429088673,
            0.0055853831610921945,
            0.033075711599518526,
        ]
    ),
    te_mid=0.0,
    te_gap=0.0025045043181500743,
    le_weight=0.1481633730417433,
)
SEED = CSTSeed(
    CST638.au,
    CST638.al,
    CST638.te_mid,
    CST638.te_gap,
    ref_t=0.121082649813989,
    rms_error=0.0,
    max_error=0.0,
    le_weight=CST638.le_weight,
)
MESHES = ((200, 0.25), (240, 0.1))


def target_lifts(center):
    if not 0.15 <= center <= 1.40:
        raise ValueError("Multipoint target_cl must be between 0.15 and 1.40")
    return tuple(round(center + offset, 12) for offset in (-0.10, -0.05, 0, 0.05, 0.10))


def score_multipoint(candidate, reference):
    """Rows are matched panel settings, columns are the five requested lift values."""
    cd, ref = np.asarray(candidate, dtype=float), np.asarray(reference, dtype=float)
    if cd.shape != ref.shape or cd.shape not in ((1, 5), (2, 5)):
        raise ValueError("Expected five matched drag values per panel setting")
    if not (np.isfinite(cd).all() and np.isfinite(ref).all() and cd.min() > 0 and ref.min() > 0):
        raise ValueError("Only finite positive drag values may be scored")
    ratios = np.max(cd / ref, axis=0)
    mean_ratio, worst_ratio = float(ratios.mean()), float(ratios.max())
    return {
        "score": 0.5 * (mean_ratio + worst_ratio),
        "mean_ratio": mean_ratio,
        "worst_ratio": worst_ratio,
        "all_points_improved": worst_ratio < 1,
    }


def _reason(points, lifts):
    return ", ".join(
        f"{cl:g} {point.reason or 'missing'}"
        for cl, point in zip(lifts, points, strict=True)
        if not point.feasible
    )


def _screen(design, configs, runner, executor):
    # Isolate each lift solve. No boundary-layer state is carried across lift targets.
    return list(executor.map(lambda cfg: _screen_cl(design, cfg, runner), configs))


def _search(cfg, runner, lifts, history):
    bounds = cst_param_bounds(cfg.t_min, cfg.t_max)
    rng = np.random.default_rng(cfg.seed)
    initial = _initial_population(SEED, bounds, rng)
    configs = [replace(cfg, target_cl=cl) for cl in lifts]
    with ThreadPoolExecutor(max_workers=len(lifts)) as pool:
        ref = _screen(CST638, configs, runner, pool)
        reason = _reason(ref, lifts)
        if reason:
            return None, f"CST 638 screening failed at Cl {reason}"
        ref_cd = [[p.cd for p in ref]]

        def objective(vec):
            idx = len(history)
            design = build_cst_design(SEED, vec, f"MP {idx + 1}")
            valid, why, geom = check_cst_constraints(design, cfg.t_min, cfg.t_max)
            row = dict(
                name=design.name,
                stage="multipoint",
                generation=idx // POPULATION,
                params=vec.tolist(),
                feasible=False,
                reason=why,
                score=None,
                **geom,
            )
            history.append(row)
            if not valid:
                return np.inf
            points = _screen(design, configs, runner, pool)
            for cl, point in zip(lifts, points, strict=True):
                row[f"cd_{cl:g}"] = point.cd
                row[f"cm_{cl:g}"] = point.cm
            row["reason"] = _reason(points, lifts)
            if row["reason"]:
                return np.inf
            row.update(score_multipoint([[p.cd for p in points]], ref_cd), feasible=True)
            return row["score"]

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
    return {
        "generations": result.nit,
        "evaluations": result.nfev,
        "converged": bool(result.success and isfinite(result.fun)),
        "population": POPULATION,
        "message": str(result.message),
    }, ""


def _verify(design, cfg, runner, lifts, reference=None):
    """Reuse a full rising polar for every target at a given resolution."""
    points = [{"cl": cl} for cl in lifts]
    failures = []
    polars = []
    for prefix, (panels, step) in zip(("", "refined_"), MESHES, strict=True):
        center, df = _simulate(design, cfg, runner, step=step, panels=panels)
        polars.append(df)
        if df is None:
            failures.append(f"{panels} panels {center.reason}")
            continue
        metrics = [evaluate_polar(df, cl, cfg.max_abs_cm, step) for cl in lifts]
        reason = _reason(metrics, lifts)
        if reason:
            failures.append(f"{panels} panels at Cl {reason}")
        for point, m in zip(points, metrics, strict=True):
            point.update({prefix + key: getattr(m, key) for key in ("alpha", "cd", "cm")})

    eligible, why, geom = check_cst_constraints(design, cfg.t_min, cfg.t_max)
    if not eligible and reference is not None:
        failures.append(why)
    row = {
        "name": design.name,
        "stage": "verify",
        "origin": "baseline" if reference is None else "multipoint",
        "cst": design.geometry().meta,
        "m": geom["c_max"],
        "p": geom["x_c"],
        "t": geom["t_max"],
        "points": points,
        "eligible": eligible,
        "feasible": not failures,
        "reason": ", ".join(failures),
        "score": None,
    }
    if not failures:

        def drag(records):
            return [[p[k] for p in records] for k in ("cd", "refined_cd")]

        row.update(
            score_multipoint(drag(points), drag(reference["points"] if reference else points))
        )
    return row, polars


def run_multipoint_optimization(cfg, out, runner):
    lifts = target_lifts(cfg.target_cl)
    baseline, baseline_polars = _verify(CST638, cfg, runner, lifts)
    polars = {CST638.name: baseline_polars}
    history, checks, verified = [], [baseline], []
    if baseline["feasible"]:
        evolution, status = _search(cfg, runner, lifts, history)
    else:
        evolution, status = None, f"CST 638 verification failed. {baseline['reason']}"

    # Don't count a copy of the starting section as an independently verified challenger.
    ref_vec = np.r_[SEED.ref_t, np.zeros(10)]
    candidates = (r for r in history if not np.allclose(r["params"], ref_vec, rtol=0, atol=1e-10))
    for row in _shortlist(candidates, score="score", separation=0.002):
        design = build_cst_design(SEED, row["params"], row["name"])
        check, sweeps = _verify(design, cfg, runner, lifts, baseline)
        check.update(screening_score=row["score"], generation=row["generation"])
        checks.append(check)
        if check["feasible"]:
            verified.append(check)
            polars[design.name] = sweeps

    verified.sort(key=lambda r: r["score"])
    winner = None
    if verified:
        winner = verified[0]
        status = "Selected the lowest verified multipoint score."
        if baseline["eligible"] and winner["score"] >= 1:
            winner = baseline
            status = "Retained CST 638. No verified challenger improved the score."
    elif not status:
        status = "No distinct candidate passed multipoint verification."

    summary = {
        "config": asdict(cfg),
        "targets": list(lifts),
        "baseline": baseline,
        "winner": winner,
        "verified_finalists": verified,
        "status": status,
        "evolution": evolution,
        "counts": {
            "feasible": sum(r["feasible"] for r in history),
            "errors": sum(
                any(
                    tag in r["reason"]
                    for tag in ("timeout", "solver_error", "no_cl_solution", "invalid_cl_solution")
                )
                for r in history
            ),
        },
    }
    for label, row in (("baseline", baseline), ("best", winner)):
        if row is None:
            continue
        CSTDesign(row["name"], **row["cst"]).geometry().export_dat(out / f"{label}.dat")
        for suffix, df in zip(("", "_refined"), polars[row["name"]], strict=True):
            if df is not None:
                df.to_csv(out / f"{label}{suffix}_polar.csv", index=False)
    if verified:
        CSTDesign(verified[0]["name"], **verified[0]["cst"]).geometry().export_dat(
            out / "best_cst.dat"
        )
    records = pd.DataFrame(history + checks)
    records.to_csv(out / "history.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    write_report(out, summary, records)
    return summary
