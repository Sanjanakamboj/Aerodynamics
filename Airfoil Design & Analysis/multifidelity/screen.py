"""Screen seeded refinements of RC 596 and select two shapes for CFD."""

import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from aerodynamic_analysis import run_polar
from cfd import LIFTS, REYNOLDS
from geometry_generator.cst import CSTDesign
from optimization.cst import _screen_cl
from optimization.multipoint import _search, score_multipoint
from optimization.refine import RC596, REFINE_SEED, build_refinement
from optimization.search import OptimizationConfig

from . import DESIGNS

SEEDS = (42, 137, 271, 811)
CONFIG = OptimizationConfig(mode="refine", baseline="RC596")
MIN_REFERENCE_RMS = 0.00050
MIN_SHORTLIST_RMS = 0.00012
MIN_FINALIST_RMS = 0.00075


def screen(out: Path, seed: int, generations: int):
    """Reuse the 32-member refinement search and its 160-panel screening."""
    cfg = replace(CONFIG, seed=seed, de_maxiter=generations)
    cfg.validate()
    history = []
    settings = [replace(cfg, reynolds=re) for re in REYNOLDS]
    result, error = _search(
        cfg, run_polar, LIFTS, history, RC596, REFINE_SEED, settings, build_refinement
    )
    if error:
        raise RuntimeError(error)
    out.mkdir(parents=True, exist_ok=True)
    for row in history:
        row["params"] = json.dumps(row["params"], allow_nan=False)
    pd.DataFrame(history).to_csv(out / f"history-{seed}.csv", index=False)
    return result


def _ordinates(design):
    # All refinement geometries share RC 596's 200 cosine stations per surface.
    foil = design.geometry()
    return np.concatenate((foil.yu, foil.yl))


def _rms(a, b):
    return float(np.sqrt(np.mean((a - b) ** 2)))


def _shortlist(out):
    histories = pd.concat(
        pd.read_csv(out / f"history-{s}.csv", float_precision="round_trip").assign(
            seed=s
        )
        for s in SEEDS
    )
    valid = histories[histories.feasible.eq(True) & np.isfinite(histories.score)]
    baseline = _ordinates(RC596)
    kept = []
    for row in valid.sort_values("score", kind="stable").itertuples():
        design = build_refinement(REFINE_SEED, json.loads(row.params), row.name)
        y = _ordinates(design)
        distance = _rms(y, baseline)
        if distance < MIN_REFERENCE_RMS or any(
            _rms(y, z) < MIN_SHORTLIST_RMS for z in kept
        ):
            continue
        kept.append(y)
        yield (
            design,
            y,
            {
                "seed": row.seed,
                "candidate": row.name,
                "generation": row.generation,
                "params": row.params,
                "screening_score": row.score,
                "rms_rc596": distance,
                "validated_score": None,
                "mean_ratio": None,
                "worst_ratio": None,
                "rms_mf1": None,
                "reason": "",
                "design": "",
            },
        )
        if len(kept) == 12:
            break


def _validate(design, pool):
    """Solve each lift independently, including all 15 reference conditions."""
    settings = [
        replace(CONFIG, reynolds=re, target_cl=cl)
        for re, cl in product(REYNOLDS, LIFTS)
    ]
    points = pool.map(lambda c: _screen_cl(design, c, run_polar, panels=240), settings)
    rows, failures = [], []
    for c, point in zip(settings, points, strict=True):
        if not point.feasible:
            failures.append(f"{c.reynolds}/{c.target_cl} {point.reason or 'missing'}")
        rows.append((c.reynolds, c.target_cl, point.alpha, point.cd, point.cm))
    return pd.DataFrame(
        rows, columns=["reynolds", "cl", "alpha", "cd", "cm"]
    ), ", ".join(failures)


def select(out: Path) -> dict[str, CSTDesign]:
    """Rank complete 240-panel results, then enforce separation from the best."""
    designs = {"RC596": RC596}
    records, valid = [], []
    with ThreadPoolExecutor(max_workers=3) as pool:
        ref, error = _validate(RC596, pool)
        if error:
            raise RuntimeError(f"RC 596 validation failed at {error}")
        points = {"RC596": ref}
        for design, y, row in _shortlist(out):
            records.append(row)
            data, row["reason"] = _validate(design, pool)
            if row["reason"]:
                continue
            score = score_multipoint(
                data.cd.to_numpy().reshape(1, 3, 5),
                ref.cd.to_numpy().reshape(1, 3, 5),
                robust=True,
                verify=False,
            )
            row.update(
                validated_score=score["score"],
                mean_ratio=score["mean_ratio"],
                worst_ratio=score["worst_ratio"],
            )
            valid.append((row, design, y, data))

    valid.sort(key=lambda item: item[0]["validated_score"])
    for row, design, y, data in valid:
        row["rms_mf1"] = _rms(y, valid[0][2])
        if "MF1" in designs and row["rms_mf1"] < MIN_FINALIST_RMS:
            row["reason"] = "too_close_to_MF1"
        elif "MF2" in designs:
            row["reason"] = "lower_rank"
        else:
            key = DESIGNS[len(designs)]
            row["design"] = key
            designs[key] = replace(design, name=key)
            points[key] = data
    pd.DataFrame(records).to_csv(out / "shortlist.csv", index=False)
    if "MF2" not in designs:
        raise RuntimeError("Fewer than two sufficiently distinct, validated finalists")
    pd.concat(points, names=["design", "point"]).droplevel("point").to_csv(
        out / "xfoil.csv"
    )
    return designs
