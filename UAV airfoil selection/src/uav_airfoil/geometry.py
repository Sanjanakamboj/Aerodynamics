"""Airfoil geometry loading and light validation.

Coordinates are stored as plain Selig-format .dat files under data/airfoils/. This
module's job is narrow and boring on purpose: read coordinates, sanity-check them, and
hand back a clean numpy array plus a display name. All aerodynamic analysis lives in
xfoil_runner.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

DEFAULT_AIRFOIL_DIR = Path(__file__).resolve().parents[2] / "data" / "airfoils"


@dataclass(frozen=True)
class Airfoil:
    """A named airfoil geometry.

    Attributes:
        name: Short identifier used in filenames, plot legends, and XFOIL NAME commands
            (e.g. "e387").
        coords: (N, 2) array of (x/c, y/c) coordinates, one continuous loop starting near
            the trailing edge, over the upper surface to the leading edge, and back along
            the lower surface to the trailing edge (Selig ordering).
        source_path: Path the coordinates were read from, kept for provenance.
    """

    name: str
    coords: np.ndarray
    source_path: Path

    @property
    def thickness_over_chord(self) -> float:
        """Approximate max thickness (t/c), computed from the raw coordinate loop.

        This is a coordinate-based estimate (max vertical separation between points at
        matching-ish x stations), adequate for reporting/screening -- not a substitute
        for XFOIL's own thickness reporting, which is used wherever precision matters.
        """
        x, y = self.coords[:, 0], self.coords[:, 1]
        # Split into upper/lower by sign of y at each x isn't robust for a raw loop;
        # instead bin by x and take (max y - min y) per bin.
        bins = np.linspace(0.0, 1.0, 101)
        idx = np.digitize(x, bins)
        thickness = 0.0
        for b in range(1, len(bins)):
            y_in_bin = y[idx == b]
            if y_in_bin.size >= 2:
                thickness = max(thickness, float(y_in_bin.max() - y_in_bin.min()))
        return thickness


def load_airfoil(name: str, airfoil_dir: Path | None = None) -> Airfoil:
    """Load an airfoil by name from a directory of Selig-format .dat files.

    Args:
        name: Base filename without extension, e.g. "e387" for "e387.dat".
        airfoil_dir: Directory to search; defaults to data/airfoils in the repo root.

    Raises:
        FileNotFoundError: if the .dat file does not exist.
        ValueError: if the coordinate file fails basic sanity checks (too few points,
            x not bounded in [0, 1], non-finite values).
    """
    directory = airfoil_dir or DEFAULT_AIRFOIL_DIR
    path = directory / f"{name}.dat"
    if not path.exists():
        raise FileNotFoundError(
            f"No airfoil file at {path}. Available: "
            f"{sorted(p.stem for p in directory.glob('*.dat'))}"
        )

    rows: list[tuple[float, float]] = []
    with path.open() as f:
        lines = f.readlines()

    # First line is a title/header if it doesn't parse as two floats.
    start = 0
    if lines:
        tokens = lines[0].split()
        is_header = True
        if len(tokens) == 2:
            try:
                float(tokens[0])
                float(tokens[1])
                is_header = False
            except ValueError:
                is_header = True
        if is_header:
            start = 1

    for line in lines[start:]:
        tokens = line.split()
        if len(tokens) != 2:
            continue  # skip blank lines / Lednicer-format block separators
        try:
            x, y = float(tokens[0]), float(tokens[1])
        except ValueError:
            continue
        rows.append((x, y))

    coords = np.array(rows, dtype=float)

    _validate_coords(coords, path)
    return Airfoil(name=name, coords=coords, source_path=path)


def _validate_coords(coords: np.ndarray, path: Path) -> None:
    if coords.shape[0] < 20:
        raise ValueError(
            f"{path}: only {coords.shape[0]} coordinate points found; expected a "
            "reasonably discretized airfoil (>=20 points)."
        )
    if not np.all(np.isfinite(coords)):
        raise ValueError(f"{path}: coordinate file contains non-finite values.")
    x = coords[:, 0]
    if x.min() < -0.01 or x.max() > 1.01:
        raise ValueError(
            f"{path}: x/c out of expected [0, 1] range (got [{x.min():.3f}, "
            f"{x.max():.3f}]); coordinates may not be chord-normalized."
        )
    if x.max() < 0.9:
        raise ValueError(
            f"{path}: max x/c = {x.max():.3f} is far from 1.0; file may be truncated "
            "or not include the trailing edge."
        )


def list_available_airfoils(airfoil_dir: Path | None = None) -> list[str]:
    directory = airfoil_dir or DEFAULT_AIRFOIL_DIR
    return sorted(p.stem for p in directory.glob("*.dat"))
