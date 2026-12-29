"""Run an isolated fixed-lift search from the command line or GitHub Actions."""

import argparse
import shutil
from pathlib import Path

from aerodynamic_analysis.xfoil_runner import XFOIL_BIN
from optimization.search import OptimizationConfig, run_optimization


def main(argv=None):
    cfg = OptimizationConfig()
    parser = argparse.ArgumentParser(
        description="Minimize 2D section drag at fixed lift with XFOIL.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--mode",
        choices=("grid", "de", "both", "cst"),
        default=cfg.mode,
        help="NACA grid, continuous DE, grid-seeded DE (both) or CST refinement of DE 216",
    )
    parser.add_argument(
        "--baseline",
        default=cfg.baseline,
        help="Four-digit NACA reference. CST automatically uses DE216 with the default setting.",
    )
    parser.add_argument("--reynolds", type=int, default=cfg.reynolds, help="Chord Reynolds number")
    parser.add_argument("--mach", type=float, default=cfg.mach, help="Freestream Mach number")
    parser.add_argument(
        "--target-cl", type=float, default=cfg.target_cl, help="Section lift coefficient"
    )
    parser.add_argument("--max-abs-cm", type=float, default=cfg.max_abs_cm, help="Absolute moment limit")
    parser.add_argument("--t-min", type=float, default=cfg.t_min, help="Minimum thickness/chord")
    parser.add_argument("--t-max", type=float, default=cfg.t_max, help="Maximum thickness/chord")
    parser.add_argument("--de-maxiter", type=int, default=cfg.de_maxiter, help="DE generation limit")
    parser.add_argument("--seed", type=int, default=cfg.seed, help="DE random seed")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("optimization_results"),
        help="New or empty results directory",
    )
    args = vars(parser.parse_args(argv))
    out = args.pop("output_dir")
    if args["mode"] == "cst":
        if args["baseline"] not in (cfg.baseline, "DE216"):
            parser.error("CST requires --baseline DE216 or the default baseline setting")
        args["baseline"] = "DE216"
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
