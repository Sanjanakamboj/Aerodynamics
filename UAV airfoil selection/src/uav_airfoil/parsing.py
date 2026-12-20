"""Parse XFOIL PACC polar files into a structured, verification-ready form."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .xfoil_runner import PolarRunResult

_EXPECTED_COLUMNS = ["alpha", "CL", "CD", "CDp", "CM", "Top_Xtr", "Bot_Xtr"]


@dataclass
class ParsedPolar:
    """A parsed polar plus the convergence bookkeeping needed for verification."""

    run: PolarRunResult
    data: pd.DataFrame  # columns: alpha, CL, CD, CDp, CM, Top_Xtr, Bot_Xtr
    converged_alphas: list[float]
    missing_alphas: list[float]  # requested but absent from output -> non-convergent

    @property
    def convergence_fraction(self) -> float:
        if not self.run.alphas_requested:
            return float("nan")
        return len(self.converged_alphas) / len(self.run.alphas_requested)


def parse_polar_file(polar_path: Path) -> pd.DataFrame:
    """Parse an XFOIL PACC output file into a DataFrame.

    Raises FileNotFoundError if XFOIL never wrote the file (e.g. total failure to start
    OPER/PACC), and ValueError if the file exists but has no recognizable data section --
    both are treated as hard errors, not empty-result-silently-continue.
    """
    if not polar_path.exists():
        raise FileNotFoundError(
            f"Expected polar output at {polar_path} but it does not exist -- XFOIL "
            "likely failed before reaching PACC. Check the run's .stdout for errors."
        )

    lines = polar_path.read_text().splitlines()
    header_idx = None
    for i, line in enumerate(lines):
        if line.strip().startswith("---"):
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(
            f"{polar_path}: no data section found (no '---' header separator). "
            "File may be empty, meaning zero alphas converged."
        )

    rows = []
    for line in lines[header_idx + 1 :]:
        tokens = line.split()
        if len(tokens) < 7:
            continue
        try:
            rows.append([float(t) for t in tokens[:7]])
        except ValueError:
            continue

    df = pd.DataFrame(rows, columns=_EXPECTED_COLUMNS)
    return df.sort_values("alpha").reset_index(drop=True)


def parse_run(run: PolarRunResult, alpha_tol: float = 1e-2) -> ParsedPolar:
    """Parse a PolarRunResult and cross-check requested vs. converged alphas."""
    try:
        data = parse_polar_file(run.polar_path)
    except FileNotFoundError:
        data = pd.DataFrame(columns=_EXPECTED_COLUMNS)

    converged = data["alpha"].to_numpy() if not data.empty else np.array([])
    converged_alphas: list[float] = []
    missing_alphas: list[float] = []
    for a in run.alphas_requested:
        if converged.size and np.any(np.abs(converged - a) < alpha_tol):
            converged_alphas.append(a)
        else:
            missing_alphas.append(a)

    return ParsedPolar(
        run=run,
        data=data,
        converged_alphas=converged_alphas,
        missing_alphas=missing_alphas,
    )
