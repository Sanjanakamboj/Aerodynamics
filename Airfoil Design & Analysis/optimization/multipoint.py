"""Compare CST sections at five lifts and either one or three Reynolds numbers."""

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

from .cst import POPULATION, _initial_population, _screen_cl, _screen_lifts, _shortlist
from .holdout import run_holdout
from .multipoint_report import write_report
from .refine import RC596, REFINE_SEED, build_refinement, refine_search_space
from .search import ROBUST_MODES, _simulate, evaluate_polar, reynolds_grid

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
# GitHub Actions 52547478813, winner.cst. Preserve the original reference even
# when the requested thickness interval clips the first population member.
MP1227 = CSTDesign(
    name="MP 1227",
    au=np.array(
        [
            0.16330541769925336,
            0.2228376777372324,
            0.2055713073449581,
            0.20578580835966065,
            0.22993322030699478,
            0.2894976576035164,
        ]
    ),
    al=np.array(
        [
            -0.16330541769925336,
            -0.15633783885799035,
            -0.032792719456850014,
            -0.07425203985631003,
            -0.00390152496300028,
            0.007495671990089464,
        ]
    ),
    te_mid=0.0,
    te_gap=0.0025045043181500743,
    le_weight=0.1481633730417433,
)
ROBUST_SEED = CSTSeed(
    MP1227.au,
    MP1227.al,
    MP1227.te_mid,
    MP1227.te_gap,
    ref_t=0.12019921508716748,
    rms_error=0.0,
    max_error=0.0,
    le_weight=MP1227.le_weight,
)
MESHES = ((200, 0.25), (240, 0.1))


def target_lifts(center):
    if not 0.15 <= center <= 1.40:
        raise ValueError("Multipoint target_cl must be between 0.15 and 1.40")
    return tuple(round(center + offset, 12) for offset in (-0.10, -0.05, 0, 0.05, 0.10))


def score_multipoint(candidate, reference, *, robust=False, verify=None):
    """Compare like resolutions before averaging over operating points."""
    cd, ref = np.asarray(candidate, dtype=float), np.asarray(reference, dtype=float)
    shape = (3, 5) if robust else (5,)
    panels = (1, 2) if verify is None else ((2,) if verify else (1,))
    if cd.shape != ref.shape or cd.shape[1:] != shape or cd.shape[0] not in panels:
        raise ValueError(f"Expected matched panel settings with drag grid {shape}")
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
        f"{cl} {point.reason or 'missing'}"
        for cl, point in zip(lifts, points, strict=True)
        if not point.feasible
    )


def _search(cfg, runner, lifts, history, reference, seed, settings, build):
    rng = np.random.default_rng(cfg.seed)
    robust = cfg.mode in ROBUST_MODES
    if cfg.mode == "refine":
        bounds, initial = refine_search_space(seed, cfg.t_min, cfg.t_max, rng)
    else:
        bounds = cst_param_bounds(cfg.t_min, cfg.t_max)
        initial = _initial_population(seed, bounds, rng)
    if cfg.mode == "robust":
        # MP 1227 is close to the lower thickness bound. Include small local
        # variations alongside the original medium and broad search samples.
        initial[1:12] = initial[0] + 0.2 * (initial[1:12] - initial[0])
    configs = settings if robust else [replace(cfg, target_cl=cl) for cl in lifts]
    tags = [f"{c.reynolds}_{cl:g}" if robust else f"{cl:g}" for c in settings for cl in lifts]
    with ThreadPoolExecutor(max_workers=len(configs)) as pool:

        def screen(design):
            if robust:
                groups = pool.map(lambda c: _screen_lifts(design, c, runner, lifts), configs)
                return [p for group in groups for p in group]
            return list(pool.map(lambda c: _screen_cl(design, c, runner), configs))

        def drag(points):
            values = np.array([p.cd for p in points])
            return values.reshape(1, 3, 5) if robust else values.reshape(1, 5)

        ref = screen(reference)
        reason = _reason(ref, tags)
        if reason:
            return None, f"{reference.name} screening failed at {reason}"
        ref_cd = drag(ref)
        prefix = {"multipoint": "MP", "robust": "RC", "refine": "RF"}[cfg.mode]

        def objective(vec):
            idx = len(history)
            design = build(seed, vec, f"{prefix} {idx + 1}")
            valid, why, geom = check_cst_constraints(design, cfg.t_min, cfg.t_max)
            row = dict(
                name=design.name,
                stage=cfg.mode,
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
            points = screen(design)
            for tag, point in zip(tags, points, strict=True):
                row[f"cd_{tag}"] = point.cd
                row[f"cm_{tag}"] = point.cm
            row["reason"] = _reason(points, tags)
            if row["reason"]:
                return np.inf
            row.update(
                score_multipoint(drag(points), ref_cd, robust=robust, verify=False), feasible=True
            )
            return row["score"]

        result = differential_evolution(
            objective,
            bounds,
            init=initial,
            rng=rng,
            maxiter=cfg.de_maxiter,
            polish=False,
            tol=0.0002 if robust else 0.001,
            disp=True,
        )
    return {
        "generations": result.nit,
        "evaluations": result.nfev,
        "converged": bool(result.success and isfinite(result.fun)),
        "population": POPULATION,
        "message": str(result.message),
    }, ""


def _sweep_pair(design, cfg, runner, lifts):
    """Reuse a full rising polar for each lift target at the same Re and resolution."""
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
    return points, polars, failures


def _verify(design, cfg, runner, lifts, settings, reference=None):
    robust = cfg.mode in ROBUST_MODES
    points, polars, failures = [], {}, []
    with ThreadPoolExecutor(max_workers=len(settings)) as pool:
        results = pool.map(lambda c: _sweep_pair(design, c, runner, lifts), settings)
        for current, (group, sweeps, errors) in zip(settings, results, strict=True):
            if robust:
                for point in group:
                    point["reynolds"] = current.reynolds
            points.extend(group)
            polars[current.reynolds] = sweeps
            failures.extend(f"Re {current.reynolds} {err}" for err in errors)

    eligible, why, geom = check_cst_constraints(design, cfg.t_min, cfg.t_max)
    if not eligible and reference is not None:
        failures.append(why)
    row = {
        "name": design.name,
        "stage": "verify",
        "origin": "baseline" if reference is None else cfg.mode,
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
            values = np.array([[p[k] for p in records] for k in ("cd", "refined_cd")])
            return values.reshape(2, 3, 5) if robust else values

        row.update(
            score_multipoint(
                drag(points),
                drag(reference["points"] if reference else points),
                robust=robust,
                verify=True,
            )
        )
    return row, polars


def run_multipoint_optimization(cfg, out, runner):
    lifts = target_lifts(cfg.target_cl)
    robust = cfg.mode in ROBUST_MODES
    refine = cfg.mode == "refine"
    reference, seed, build = {
        "multipoint": (CST638, SEED, build_cst_design),
        "robust": (MP1227, ROBUST_SEED, build_cst_design),
        "refine": (RC596, REFINE_SEED, build_refinement),
    }[cfg.mode]
    reynolds = reynolds_grid(cfg.reynolds) if robust else (cfg.reynolds,)
    settings = [replace(cfg, reynolds=re) for re in reynolds]
    baseline, baseline_polars = _verify(reference, cfg, runner, lifts, settings)
    polars = {reference.name: baseline_polars}
    history, checks, verified = [], [baseline], []
    if baseline["feasible"]:
        evolution, status = _search(cfg, runner, lifts, history, reference, seed, settings, build)
    else:
        evolution, status = None, f"{reference.name} verification failed. {baseline['reason']}"

    # Don't count a copy of the starting section as an independently verified challenger.
    ref_vec = np.r_[seed.ref_t, np.zeros(11 if refine else 10)]
    candidates = (r for r in history if not np.allclose(r["params"], ref_vec, rtol=0, atol=1e-10))
    for row in _shortlist(
        candidates, score="score", separation=0.0005 if robust else 0.002, limit=12 if refine else 8
    ):
        design = build(seed, row["params"], row["name"])
        check, sweeps = _verify(design, cfg, runner, lifts, settings, baseline)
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
            status = f"Retained {reference.name}. No verified challenger improved the score."
    elif not status:
        status = "No distinct candidate passed multipoint verification."

    summary = {
        "config": asdict(cfg),
        "reynolds_grid": list(reynolds),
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
    exports = [("baseline", baseline), ("best", winner)]
    if refine and verified:
        # Keep the extra points out of both the search and the choice of finalist.
        challenger = verified[0]
        candidate = CSTDesign(challenger["name"], **challenger["cst"])
        summary["holdout"] = run_holdout(reference, candidate, cfg, runner, reynolds, lifts)
        if winner is baseline:
            exports.append(("challenger", challenger))
    for label, row in exports:
        if row is None:
            continue
        CSTDesign(row["name"], **row["cst"]).geometry().export_dat(out / f"{label}.dat")
        for re, sweeps in polars[row["name"]].items():
            tag = f"_Re{re}" if robust else ""
            for suffix, df in zip(("", "_refined"), sweeps, strict=True):
                if df is not None:
                    df.to_csv(out / f"{label}{tag}{suffix}_polar.csv", index=False)
    if verified:
        CSTDesign(verified[0]["name"], **verified[0]["cst"]).geometry().export_dat(
            out / "best_cst.dat"
        )
    records = pd.DataFrame(history + checks)
    records.to_csv(out / "history.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    write_report(out, summary, records)
    return summary
