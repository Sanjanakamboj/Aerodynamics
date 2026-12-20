"""Reproducible XFOIL invocation.

Design choices (see docs/03_analysis_methodology.md and docs/05_verification_plan.md):
  - Alpha points are run sequentially via `ALFA` within one OPER session so each point
    warm-starts from the previous converged solution (standard XFOIL practice, improves
    convergence through the moderate-alpha range).
  - Convergence is checked two ways: (1) XFOIL's own "VISCAL:  Convergence failed"
    message in stdout -- the per-operating-point signal, not the much noisier internal
    "MRCHDU: Convergence failed" boundary-layer sub-iteration chatter that fires
    routinely even on runs that ultimately converge -- and (2) whether the requested
    alpha actually produced a row in the PACC output file. Both are recorded; (2) is the
    ground truth used for pass/fail, (1) is a cross-check, and a mismatch between them is
    itself useful diagnostic information, not just noise.
  - Panel count and Ncrit are explicit arguments, never silently defaulted deep inside
    this module, so every run is traceable to the settings documented in the methodology.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from .geometry import Airfoil

XFOIL_BIN = "xfoil"
DEFAULT_TIMEOUT_S = 180


@dataclass
class PolarRunResult:
    """Everything Milestone 1's verification needs from one XFOIL run."""

    airfoil_name: str
    reynolds: float
    mach: float
    ncrit: float
    n_panels: int
    alphas_requested: list[float]
    polar_path: Path
    stdout: str
    n_alphas_requested: int = field(init=False)
    n_convergence_failed_messages: int = field(init=False)

    def __post_init__(self) -> None:
        self.n_alphas_requested = len(self.alphas_requested)
        # NB: XFOIL emits "MRCHDU: Convergence failed" chatter for individual internal
        # boundary-layer marching sub-iterations, routinely, even on runs that ultimately
        # converge -- that string is not a useful per-point diagnostic. The line that
        # actually means "this operating point's overall viscous solution did not
        # converge" is "VISCAL:  Convergence failed"; count only that one. The
        # ground-truth check is still parsing.ParsedPolar.missing_alphas (whether a row
        # was actually written to the polar file), which this count should roughly track.
        self.n_convergence_failed_messages = self.stdout.count("VISCAL:  Convergence failed")


def _build_script(
    dat_filename: str,
    airfoil_name: str,
    n_panels: int,
    reynolds: float,
    mach: float,
    ncrit: float,
    alphas: list[float],
    polar_filename: str,
    max_iter: int,
    independent_points: bool = False,
) -> str:
    lines = [
        "PLOP",
        "G F",  # disable graphics window -- headless
        "",
        f"LOAD {dat_filename}",
        airfoil_name,
        "PPAR",
        f"N {n_panels}",
        "",
        "",
        "OPER",
        f"ITER {max_iter}",
        f"VISC {reynolds}",
        f"MACH {mach}",
        "VPAR",
        f"N {ncrit}",
        "",
        "PACC",
        polar_filename,
        "",
    ]
    for a in alphas:
        if independent_points:
            # Reset the boundary-layer solution before every point instead of
            # warm-starting from the previous alpha's converged state. Opt-in and off
            # by default -- see run_polar_sweep's `independent_points` argument docstring
            # for why this exists (a diagnosed sequential-warm-start failure mode found
            # for S1223 in Milestone 2; see docs/05_verification_plan.md discussion).
            lines.append("INIT")
        lines.append(f"ALFA {a:.3f}")
    lines += ["PACC", "", "QUIT", ""]
    return "\n".join(lines)


def run_polar_sweep(
    airfoil: Airfoil,
    reynolds: float,
    alphas: list[float],
    mach: float = 0.0,
    ncrit: float = 9.0,
    n_panels: int = 200,
    max_iter: int = 200,
    work_dir: Path | None = None,
    timeout_s: float = DEFAULT_TIMEOUT_S,
    independent_points: bool = False,
) -> PolarRunResult:
    """Run one XFOIL viscous polar sweep and return the raw run artifacts.

    This function does not parse or judge the result -- see parsing.py for that. It is
    responsible only for invoking XFOIL correctly and reproducibly and returning
    everything needed to check what actually happened.

    independent_points: if True, reset the boundary-layer solution (XFOIL `INIT`)
        before every alpha instead of warm-starting from the previous point's converged
        state. Default False preserves the exact Milestone 1 sequential-sweep behavior
        for every existing call site. This exists because Milestone 2 found that
        sequential warm-starting can, for at least one candidate (S1223, a highly
        cambered high-lift section), cascade a single bad boundary-layer state across
        nearly the entire subsequent sweep -- collapsing convergence on points that are
        individually easy to solve. Diagnosing/comparing that failure mode is exactly
        what this flag is for; it does not change the default pipeline.
    """
    tmp_ctx = tempfile.TemporaryDirectory() if work_dir is None else None
    directory = work_dir if work_dir is not None else Path(tmp_ctx.name)  # type: ignore[union-attr]
    directory.mkdir(parents=True, exist_ok=True)

    # XFOIL's stdin command tokenizer splits on whitespace, so any path containing a
    # space (e.g. this repo lives under ".../Aerospace Portfolio/...") breaks LOAD/PACC
    # if passed as a full path. Fix: copy the airfoil into the run directory and invoke
    # XFOIL with that directory as cwd, referencing everything by bare filename.
    dat_filename = f"{airfoil.name}.dat"
    shutil.copyfile(airfoil.source_path, directory / dat_filename)

    polar_filename = f"{airfoil.name}_Re{reynolds:.0f}_M{mach:.3f}_N{ncrit:.1f}_P{n_panels}.polar"
    polar_path = directory / polar_filename
    if polar_path.exists():
        polar_path.unlink()  # XFOIL PACC appends; start clean every run

    script = _build_script(
        dat_filename=dat_filename,
        airfoil_name=airfoil.name,
        n_panels=n_panels,
        reynolds=reynolds,
        mach=mach,
        ncrit=ncrit,
        alphas=alphas,
        polar_filename=polar_filename,
        max_iter=max_iter,
        independent_points=independent_points,
    )

    try:
        proc = subprocess.run(
            [XFOIL_BIN],
            input=script,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
            cwd=directory,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            f"XFOIL timed out after {timeout_s}s for {airfoil.name} at Re={reynolds:.0f} "
            f"(this usually means it hung on a hard-to-converge alpha; consider a "
            f"tighter alpha range or fewer points)."
        ) from exc

    if tmp_ctx is not None:
        # Copy polar file contents out before the tempdir is cleaned up by caller scope.
        # Since callers read polar_path immediately after this returns and before the
        # TemporaryDirectory object is garbage-collected, keep a reference alive.
        result = PolarRunResult(
            airfoil_name=airfoil.name,
            reynolds=reynolds,
            mach=mach,
            ncrit=ncrit,
            n_panels=n_panels,
            alphas_requested=list(alphas),
            polar_path=polar_path,
            stdout=proc.stdout,
        )
        result._tmp_ctx = tmp_ctx  # type: ignore[attr-defined]  # keep tempdir alive
        return result

    return PolarRunResult(
        airfoil_name=airfoil.name,
        reynolds=reynolds,
        mach=mach,
        ncrit=ncrit,
        n_panels=n_panels,
        alphas_requested=list(alphas),
        polar_path=polar_path,
        stdout=proc.stdout,
    )
