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
        # The cusp magnifies roundoff. Compare interior pressure across platforms
        # and reconstruct both pressure norms from each full profile below.
        ("cl_circ", "cl_cp", "cm_c4", "cp_int_l1"),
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


def check_joukowski(folder: Path) -> dict[tuple[str, int], float]:
    """Reconstruct full and interior pressure errors from each run's panels."""
    summary_path = folder / "joukowski.csv"
    profiles_path = folder / "joukowski_profiles.csv"
    req_summary = {"spacing", "n", "cp_rms", "cp_int_rms", "cp_int_l1", "cp_max"}
    req_profiles = {"spacing", "n", "panel", "x", "length", "cp_num", "cp_exact"}

    with (
        summary_path.open(encoding="utf-8", newline="") as sf,
        profiles_path.open(encoding="utf-8", newline="") as pf,
    ):
        s_reader = csv.DictReader(sf)
        p_reader = csv.DictReader(pf)
        if not s_reader.fieldnames or not req_summary.issubset(s_reader.fieldnames):
            raise ValueError(f"{summary_path}: missing required columns")
        if not p_reader.fieldnames or not req_profiles.issubset(p_reader.fieldnames):
            raise ValueError(f"{profiles_path}: missing required columns")

        full_rms = {}
        for srow in s_reader:
            if None in srow or None in srow.values() or not srow["spacing"]:
                raise ValueError(f"{summary_path}: malformed row {s_reader.line_num}")
            spacing, n = srow["spacing"], int(srow["n"])
            case = f"{summary_path} {spacing}/n={n}"
            if n <= 0:
                raise ValueError(f"{case}: n must be positive")

            full_sq = full_len = int_sq = int_len = int_abs = max_err = 0.0
            for expected_panel in range(n):
                prow = next(p_reader, None)
                if prow is None:
                    raise ValueError(
                        f"{case}: truncated profiles at panel {expected_panel}/{n}"
                    )
                if None in prow or None in prow.values():
                    raise ValueError(
                        f"{case}: malformed profile at panel {expected_panel}"
                    )
                if (prow["spacing"], prow["n"], prow["panel"]) != (
                    spacing,
                    str(n),
                    str(expected_panel),
                ):
                    raise ValueError(f"{case}: expected panel {expected_panel}")
                x, length, cp_num, cp_exact = (
                    _parse_finite(prow[k], str(profiles_path), p_reader.line_num, k)
                    for k in ("x", "length", "cp_num", "cp_exact")
                )
                if length <= 0.0:
                    raise ValueError(
                        f"{case}: nonpositive length at panel {expected_panel}"
                    )
                err = abs(cp_num - cp_exact)
                w_sq = length * err * err
                full_sq += w_sq
                full_len += length
                max_err = max(max_err, err)
                if x <= 0.97:
                    int_abs += length * err
                    int_sq += w_sq
                    int_len += length

            if int_len <= 0.0:
                raise ValueError(f"{case}: no interior panels with x<=0.97")

            checks = {
                "cp_rms": math.sqrt(full_sq / full_len),
                "cp_int_rms": math.sqrt(int_sq / int_len),
                "cp_int_l1": int_abs / int_len,
                "cp_max": max_err,
            }
            for field, computed in checks.items():
                recorded = _parse_finite(
                    srow[field], str(summary_path), s_reader.line_num, field
                )
                if not math.isclose(computed, recorded, rel_tol=1e-12, abs_tol=1e-14):
                    raise ValueError(
                        f"{case}: {field} mismatch "
                        f"(computed={computed:.16g}, recorded={recorded:.16g})"
                    )
            key = spacing, n
            if key in full_rms:
                raise ValueError(f"{case}: duplicate case")
            full_rms[key] = checks["cp_rms"]

        if not full_rms:
            raise ValueError(f"{summary_path}: empty summary")
        if next(p_reader, None) is not None:
            raise ValueError(f"{profiles_path}: extra trailing profile rows")
        return full_rms


def compare_joukowski(saved: Path, rebuilt: Path) -> None:
    expected = check_joukowski(saved)
    actual = check_joukowski(rebuilt)
    if expected.keys() != actual.keys():
        raise ValueError("Joukowski mesh cases differ")
    # Only these two families cluster panels quadratically at the cusp.
    for (spacing, n), value in expected.items():
        if spacing in ("uniform-theta", "cosine-x"):
            continue
        got = actual[spacing, n]
        if not math.isclose(value, got, rel_tol=1e-6, abs_tol=1e-8):
            raise ValueError(f"{spacing}/n={n}: cp_rms expected {value}, got {got}")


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
        compare_joukowski(
            study_root / "results" / "verification",
            tmp_root / "results" / "verification",
        )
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
