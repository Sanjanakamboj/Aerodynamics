"""Run a section drag search from the command line or GitHub Actions."""

import argparse
import shutil
from pathlib import Path

from aerodynamic_analysis.xfoil_runner import XFOIL_BIN
from optimization.search import (
    FIXED_BASELINES,
    SEARCH_MODES,
    OptimizationConfig,
    run_optimization,
)


def main(argv=None):
    cfg = OptimizationConfig()
    parser = argparse.ArgumentParser(
        description="Optimize 2D section drag at one or five lift coefficients with XFOIL.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--mode",
        choices=SEARCH_MODES,
        default=cfg.mode,
        help="NACA grid, DE, both, CST, multipoint, robust or RC 596 refinement with nose camber",
    )
    parser.add_argument(
        "--baseline",
        default=cfg.baseline,
        help="Leave at 2412 for automatic DE216 (cst), CST638 (multipoint), MP1227 (robust) or RC596 (refine).",
    )
    parser.add_argument(
        "--reynolds",
        type=int,
        default=cfg.reynolds,
        help="Chord Reynolds number. Robust and refine use 0.75, 1 and 1.25 times this value.",
    )
    parser.add_argument("--mach", type=float, default=cfg.mach, help="Freestream Mach number")
    parser.add_argument(
        "--target-cl",
        type=float,
        default=cfg.target_cl,
        help="Multipoint, robust and refine test the center (0.15–1.40) and ±0.05, ±0.10.",
    )
    parser.add_argument(
        "--max-abs-cm", type=float, default=cfg.max_abs_cm, help="Absolute moment limit"
    )
    parser.add_argument("--t-min", type=float, default=cfg.t_min, help="Minimum thickness/chord")
    parser.add_argument("--t-max", type=float, default=cfg.t_max, help="Maximum thickness/chord")
    parser.add_argument(
        "--de-maxiter",
        type=int,
        default=cfg.de_maxiter,
        help="DE generation limit (1–25, or 1–60 for multipoint, robust and refine)",
    )
    parser.add_argument("--seed", type=int, default=cfg.seed, help="DE random seed")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("optimization_results"),
        help="New or empty results directory",
    )
    args = vars(parser.parse_args(argv))
    out = args.pop("output_dir")
    reference = FIXED_BASELINES.get(args["mode"])
    if reference is not None:
        if args["baseline"] not in (cfg.baseline, reference):
            parser.error(f"{args['mode']} requires --baseline {reference} or the default setting")
        args["baseline"] = reference
    if not shutil.which(XFOIL_BIN):
        parser.error("Install xfoil on PATH or set XFOIL_BIN to the executable's absolute path")
    try:
        result = run_optimization(OptimizationConfig(**args), out)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print((out / "summary.md").read_text())
    return 0 if result["winner"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
