"""Validate search settings and dispatch NACA and CST optimizations."""

from dataclasses import asdict, dataclass
from itertools import pairwise, product
from pathlib import Path
from subprocess import TimeoutExpired
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

from aerodynamic_analysis import PolarRequest, run_polar
from geometry_generator import generate_naca4, generate_parametric

from .reporting import write_results

FIXED_BASELINES = {"cst": "DE216", "multipoint": "CST638", "robust": "MP1227", "refine": "RC596"}
ROBUST_MODES = ("robust", "refine")
MULTIPOINT_MODES = ("multipoint", *ROBUST_MODES)
SEARCH_MODES = ("grid", "de", "both", *FIXED_BASELINES)
RE_BOUNDS = (10_000, 10_000_000)


def reynolds_grid(center: int) -> tuple[int, ...]:
    """Vary Reynolds number at fixed Mach, rounding each setting to an integer."""
    if (
        isinstance(center, bool)
        or not isinstance(center, int)
        or not RE_BOUNDS[0] <= center <= RE_BOUNDS[1]
    ):
        raise ValueError("Expected an integer Reynolds number within the solver range")
    grid = tuple(round(center * factor) for factor in (0.75, 1.0, 1.25))
    if grid[0] < RE_BOUNDS[0] or grid[-1] > RE_BOUNDS[1]:
        raise ValueError(f"Reynolds numbers {grid} must all fall within {RE_BOUNDS}")
    return grid


@dataclass(frozen=True)
class OptimizationConfig:
    mode: str = "both"
    reynolds: int = 200_000
    mach: float = 0.044
    target_cl: float = 0.49
    max_abs_cm: float = 0.1
    baseline: str = "2412"
    t_min: float = 0.12
    t_max: float = 0.14
    de_maxiter: int = 6
    seed: int = 42

    def validate(self):
        if self.mode not in SEARCH_MODES:
            raise ValueError(f"Choose one of {', '.join(SEARCH_MODES)}")
        code = self.baseline
        reference = FIXED_BASELINES.get(self.mode)
        if reference is not None:
            if code != reference:
                raise ValueError(f"{self.mode} compares against {reference}")
        elif not (
            len(code) == 4
            and code.isascii()
            and code.isdigit()
            and (code[0] == "0") == (code[1] == "0")
            and 6 <= int(code[2:]) <= 24
        ):
            raise ValueError(
                "Use a four-digit NACA baseline with 6–24% thickness, e.g. 2412 or 0012"
            )
        # Keep all five multipoint targets within the single-point lift range.
        multipoint = self.mode in MULTIPOINT_MODES
        cl_min, cl_max = (0.15, 1.40) if multipoint else (0.05, 1.5)
        for key, lo, hi in [
            ("reynolds", *RE_BOUNDS),
            ("mach", 0, 0.3),
            ("target_cl", cl_min, cl_max),
            ("max_abs_cm", 0.01, 0.5),
            ("de_maxiter", 1, 60 if multipoint else 25),
            ("seed", 0, 1_000_000),
        ]:
            if not lo <= getattr(self, key) <= hi:
                raise ValueError(f"{key} must be between {lo} and {hi}")
        if not all(isinstance(x, int) for x in (self.reynolds, self.de_maxiter, self.seed)):
            raise ValueError("Reynolds number, generations and seed must be integers")
        if self.mode in ROBUST_MODES:
            reynolds_grid(self.reynolds)
        if not 0.06 <= self.t_min <= self.t_max <= 0.24:
            raise ValueError("Require 0.06 <= t_min <= t_max <= 0.24")
        if self.mode in {"grid", "both"} and not default_grid_candidates(self.t_min, self.t_max):
            raise ValueError("Grid needs at least one whole percentage thickness. Try de mode.")


class Design(NamedTuple):
    m: float
    p: float
    t: float
    name: str

    def geometry(self):
        return generate_parametric(self.m, self.p, self.t, name=self.name)


def default_grid_candidates(t_min=0.12, t_max=0.14):
    """Each symmetric thickness appears only once, with p=0."""
    camber = [(0, 0), *product(range(1, 5), range(2, 6))]
    return [
        Design(m / 100, p / 10, t / 100, f"NACA {m}{p}{t:02d}")
        for t in range(6, 25)
        if t_min <= t / 100 <= t_max
        for m, p in camber
    ]


@dataclass(frozen=True)
class PolarMetrics:
    reason: str = ""
    alpha: float | None = None
    cd: float | None = None
    cm: float | None = None
    exact: bool = False

    @property
    def feasible(self):
        return not self.reason and self.cd is not None


def evaluate_polar(df, target_cl, max_abs_cm, alpha_step):
    """Use the first rising branch. Never bridge missing angles or extrapolate."""
    columns = ["alpha", "CL", "CD", "CM"]
    if df is None or df.empty or not set(columns).issubset(df):
        return PolarMetrics("invalid_polar")
    rows = df.sort_values("alpha")[columns].to_numpy(dtype=float)
    if not np.isfinite(rows).all() or np.any(np.diff(rows[:, 0]) <= 0):
        return PolarMetrics("invalid_polar")
    gap = False
    for left, right in pairwise(rows):
        a0, cl0, cd0, cm0 = left
        a1, cl1, cd1, cm1 = right
        if cl0 > 0 and cl1 <= cl0:
            break
        if not cl0 <= target_cl <= cl1 or cl1 <= cl0:
            continue
        if not np.isclose(a1 - a0, alpha_step, atol=1e-6):
            # An exact right endpoint may have a valid neighbour on its other side.
            gap = True
            continue
        if min(cd0, cd1) <= 0:
            return PolarMetrics("non_positive_cd")
        f = (target_cl - cl0) / (cl1 - cl0)
        alpha = float(a0 + f * (a1 - a0))
        cd = float(cd0 + f * (cd1 - cd0))
        cm = float(cm0 + f * (cm1 - cm0))
        reason = "cm_limit" if abs(cm) > max_abs_cm else ""
        return PolarMetrics(reason, alpha, cd, cm, bool(f == 0 or f == 1))
    return PolarMetrics("alpha_gap" if gap else "no_pre_stall_bracket")


def _simulate(design, cfg, runner, step, panels):
    with TemporaryDirectory(prefix="section-") as tmp:
        dat = Path(tmp) / "section.dat"
        design.geometry().export_dat(dat)
        req = PolarRequest(
            airfoil=str(dat),
            reynolds=cfg.reynolds,
            mach=cfg.mach,
            alpha_start=-4,
            alpha_end=9,
            alpha_step=step,
            n_panels=panels,
        )
        try:
            df = runner(req, timeout=20)
            return evaluate_polar(df, cfg.target_cl, cfg.max_abs_cm, step), df
        except TimeoutExpired:
            return PolarMetrics("timeout"), None
        except (RuntimeError, ValueError, StopIteration):
            # The legacy parser may see a missing header or a truncated numeric field.
            return PolarMetrics("solver_error"), None


def run_optimization(cfg, output_dir, polar_runner=None):
    """Rank verified candidates only. A baseline outside the search is reference-only."""
    cfg.validate()
    out = Path(output_dir)
    if out.is_dir() and any(out.iterdir()):
        raise ValueError(f"Choose an empty --output-dir to avoid mixing runs in {out}")
    out.mkdir(parents=True, exist_ok=True)
    runner = polar_runner or run_polar
    if cfg.mode in MULTIPOINT_MODES:
        from .multipoint import run_multipoint_optimization

        return run_multipoint_optimization(cfg, out, runner)

    if cfg.mode == "cst":
        from .cst import run_cst_optimization

        return run_cst_optimization(cfg, out, runner)

    history, polars = [], {}
    pools = {"grid": {}, "de": {}}
    cache = {}

    def evaluate(design, stage):
        fine = stage.startswith("verify")
        step, panels = (0.25, 200) if fine else (0.5, 160)
        key = (design[:3], fine)
        if key not in cache:
            metrics, df = _simulate(design, cfg, runner, step, panels)
            cache[key] = metrics
            if fine and df is not None:
                polars[design[:3]] = df
        score = cache[key]
        row = dict(
            stage=stage,
            **design._asdict(),
            **asdict(score),
            feasible=score.feasible,
            target_cl=cfg.target_cl,
            alpha_step=step,
            panels=panels,
        )
        history.append(row)
        if not fine and score.feasible:
            pools[stage][design] = score.cd
        return row

    ref = generate_naca4(cfg.baseline)
    baseline = Design(ref.meta["m"], ref.meta["p"], ref.meta["t"], ref.name)
    reference = evaluate(baseline, "verify_baseline")
    if cfg.mode in {"grid", "both"}:
        for design in default_grid_candidates(cfg.t_min, cfg.t_max):
            evaluate(design, "grid")
        print(f"Grid complete. {len(pools['grid'])} feasible sections.", flush=True)

    evolution = None
    if cfg.mode in {"de", "both"}:
        grid = pools["grid"]
        start = min(grid, key=grid.get) if grid else None
        # A symmetric section has no camber position. Seed it inside the DE bounds.
        x0 = [start.m, start.p or 0.4, start.t] if start else None

        def objective(vec):
            m, p, t = map(float, vec)
            row = evaluate(Design(m, p if m else 0.0, t, f"DE {len(history)}"), "de")
            if row["feasible"]:
                return row["cd"]
            if row["reason"] == "cm_limit":
                return 1.0 + abs(row["cm"]) - cfg.max_abs_cm
            return np.inf

        result = differential_evolution(
            objective,
            [(0.0, 0.06), (0.2, 0.6), (cfg.t_min, cfg.t_max)],
            x0=x0,
            rng=np.random.default_rng(cfg.seed),
            maxiter=cfg.de_maxiter,
            popsize=5,
            polish=False,
            tol=0.001,
        )
        evolution = {
            "start": x0,
            "evaluations": result.nfev,
            "generations": result.nit,
            "converged": result.success,
            "message": str(result.message),
        }
        print(f"DE complete. {result.nfev} evaluations. {result.message}", flush=True)

    # Take up to three verified designs per method, trying at most six each.
    verified = []
    seen = set()
    for stage, pool in pools.items():
        attempts = count = 0
        for design in sorted(pool, key=pool.get):
            key = tuple(round(x, 6) for x in design[:3])
            if key in seen:
                continue
            seen.add(key)
            attempts += 1
            row = evaluate(design, "verify")
            row["origin"] = stage
            row["screening_cd"] = pool[design]
            if row["feasible"]:
                verified.append(row)
                count += 1
            if count == 3 or attempts == 6:
                break

    # Retain a better in-domain baseline, but never mask a failed search with it.
    eligible = baseline in pools["grid"] or (
        cfg.mode != "grid"
        and cfg.t_min <= baseline.t <= cfg.t_max
        and baseline.m <= 0.06
        and (not baseline.m or 0.2 <= baseline.p <= 0.6)
    )
    if (
        verified
        and eligible
        and reference["feasible"]
        and reference["cd"] < min(r["cd"] for r in verified)
    ):
        retained = evaluate(baseline, "verify")
        retained["origin"] = "baseline"
        verified.append(retained)

    verified.sort(key=lambda row: row["cd"])
    winner = verified[0] if verified else None
    reduction = None
    if winner and reference["cd"] is not None:
        reduction = 100 * (1 - winner["cd"] / reference["cd"])
    summary = {
        "config": asdict(cfg),
        "baseline": reference,
        "winner": winner,
        "verified_finalists": verified,
        "drag_reduction_pct": reduction,
        "evolution": evolution,
        "counts": {
            "total": len(history),
            "errors": sum(r["reason"] in {"solver_error", "timeout"} for r in history),
            "feasible_grid": len(pools["grid"]),
            "feasible_de": len(pools["de"]),
        },
    }
    chosen = Design(*(winner[k] for k in Design._fields)) if winner else None
    write_results(
        out,
        summary,
        pd.DataFrame(history),
        ref,
        polars.get(baseline[:3]),
        chosen.geometry() if chosen else None,
        polars.get(chosen[:3]) if chosen else None,
    )
    return summary
