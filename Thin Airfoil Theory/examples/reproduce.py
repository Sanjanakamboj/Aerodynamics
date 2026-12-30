"""Rebuild the studies off-tree and compare key results with the saved tables."""

import csv
import math
import tempfile
from itertools import zip_longest
from pathlib import Path

from examples import (
    flutter,
    loads,
    te_diagnostic,
    unsteady,
    validation,
    validity,
    verify_panel,
)

PHASES = (
    (verify_panel, "verification"),
    (validity, "validity"),
    (validation, "validation"),
    (loads, "loads"),
    (unsteady, "unsteady"),
    (flutter, "flutter"),
)

ARTIFACT_SUFFIXES = frozenset({".csv", ".png", ".gif"})

CORE_CSVS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "trailing_edge.csv": (
        ("case", "panels"),
        ("endpoint_proxy", "cl_circ", "upper_midpoint_cp", "upper_cp_98"),
    ),
    "verification/joukowski.csv": (
        ("spacing", "n"),
        ("cl_circ", "cm_c4", "cp_rms"),
    ),
    "validity/cases.csv": (
        ("section", "edge", "status"),
        ("m", "p", "t", "alpha_deg", "cl_tat", "cl_circ", "cm_tat", "cm_c4"),
    ),
    "validation/force_metrics.csv": (
        ("series", "section", "model", "domain", "quantity", "n"),
        ("bias", "rmse", "max_abs"),
    ),
    "loads/matched.csv": (
        ("airfoil", "model", "n_panels"),
        ("cl_target", "alpha_deg", "m30_Nm_m"),
    ),
    "unsteady/response.csv": (
        ("case",),
        ("k", "CL_re", "CL_im", "Cm_re", "Cm_im", "work"),
    ),
    "flutter/boundaries.csv": (
        ("model", "first"),
        ("U_flutter", "U_divergence", "U_first", "freq_Hz"),
    ),
}


def _inventory(root: Path) -> set[str]:
    items: set[str] = set()
    pressure = root / "pressure.png"
    if pressure.is_file():
        items.add("pressure.png")
    results_dir = root / "results"
    if results_dir.is_dir():
        for path in results_dir.rglob("*"):
            if path.is_file() and path.suffix.lower() in ARTIFACT_SUFFIXES:
                items.add(path.relative_to(root).as_posix())
    return items


def compare_inventory(expected_root: Path, actual_root: Path) -> list[str]:
    expected = _inventory(expected_root)
    actual = _inventory(actual_root)
    if "pressure.png" not in actual:
        raise ValueError("generated inventory is empty or missing pressure.png")
    missing = sorted(expected - actual)
    extra = sorted(actual - expected)
    if missing or extra:
        raise ValueError(f"inventory mismatch: missing={missing}, extra={extra}")
    for rel in sorted(actual):
        if any(
            (root / rel).stat().st_size == 0 for root in (expected_root, actual_root)
        ):
            raise ValueError(f"empty artifact: {rel}")
    return sorted(actual)


def _parse_finite(value: str, label: str, row_num: int, col: str) -> float:
    try:
        number = float(value)
    except ValueError as exc:
        raise ValueError(
            f"{label} row {row_num} col {col!r}: non-numeric value {value!r}"
        ) from exc
    if not math.isfinite(number):
        raise ValueError(
            f"{label} row {row_num} col {col!r}: non-finite value {value!r}"
        )
    return number


def compare_csv(
    expected_path: Path,
    actual_path: Path,
    exact_cols: tuple[str, ...],
    numeric_cols: tuple[str, ...],
    *,
    label: str | None = None,
    rel_tol: float = 1e-6,
    abs_tol: float = 1e-8,
) -> int:
    name = label or expected_path.name
    with (
        expected_path.open(encoding="utf-8", newline="") as ref,
        actual_path.open(encoding="utf-8", newline="") as run,
    ):
        expected, actual = csv.reader(ref), csv.reader(run)
        header = next(expected, None)
        if not header or header != next(actual, None):
            raise ValueError(f"{name}: missing or mismatched header")
        if len(set(header)) != len(header):
            raise ValueError(f"{name}: duplicate columns")
        cols = exact_cols + numeric_cols
        if not set(cols).issubset(header):
            raise ValueError(f"{name}: missing columns {set(cols) - set(header)}")
        indices = {col: header.index(col) for col in cols}
        count = 0
        for row, (a, b) in enumerate(zip_longest(expected, actual), start=2):
            if a is None or b is None:
                raise ValueError(f"{name} row {row}: row count mismatch")
            if len(a) != len(header) or len(b) != len(header):
                raise ValueError(f"{name} row {row}: column count mismatch")
            for col, i in indices.items():
                left, right = a[i], b[i]
                if col in exact_cols:
                    match = left == right
                else:
                    match = math.isclose(
                        _parse_finite(left, name, row, col),
                        _parse_finite(right, name, row, col),
                        rel_tol=rel_tol,
                        abs_tol=abs_tol,
                    )
                if not match:
                    raise ValueError(
                        f"{name} row {row} col {col!r}: expected {left!r}, got {right!r}"
                    )
            count += 1
        if not count:
            raise ValueError(f"{name}: no data rows")
        return count


def rebuild_all(root: Path) -> None:
    te_diagnostic.run_diagnostic(root)
    for module, folder in PHASES:
        module.run(root / "results" / folder)


def reproduce(study_root: Path = Path(".")) -> None:
    study_root = Path(study_root)
    with tempfile.TemporaryDirectory() as tmp_dir:
        tmp_root = Path(tmp_dir)
        rebuild_all(tmp_root)
        artifacts = compare_inventory(study_root, tmp_root)
        total_rows = 0
        for rel_path, (exact_cols, numeric_cols) in CORE_CSVS.items():
            total_rows += compare_csv(
                study_root / "results" / rel_path,
                tmp_root / "results" / rel_path,
                exact_cols,
                numeric_cols,
                label=f"results/{rel_path}",
            )
    print(
        f"OK: matched {len(artifacts)} output paths across {len(PHASES) + 1} phases "
        f"and checked selected columns in {len(CORE_CSVS)} CSVs ({total_rows} rows)."
    )


if __name__ == "__main__":
    reproduce()
