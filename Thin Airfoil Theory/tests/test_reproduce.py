from pathlib import Path

import numpy as np
import pytest

from examples.reproduce import (
    check_joukowski,
    compare_csv,
    compare_inventory,
    compare_joukowski,
)
from examples.te_diagnostic import _upper_cp_98


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def test_upper_cp_98_handles_nonmonotone_nose() -> None:
    x = np.array([0.04, 0.01, 0.25, 0.50, 0.96, 1.00])
    cp = np.array([0.9, 1.0, -0.8, -0.5, 0.1, 0.3])
    assert _upper_cp_98(x, cp) == pytest.approx(0.2)


@pytest.mark.parametrize(
    ("x", "cp"),
    [
        ([0.5, 0.95, 0.90, 0.99], [0.0, 0.1, 0.2, 0.3]),
        ([0.5, 0.95, 0.95, 0.99], [0.0, 0.1, 0.2, 0.3]),
        ([0.1, 0.6, 0.4, 0.99], [0.0, 0.1, 0.2, 0.3]),
        ([0.1, 0.5, 0.97], [0.0, 0.1, 0.2]),
        ([0.1, 0.985, 0.995], [0.0, 0.1, 0.2]),
        ([0.5, 0.96, 1.0], [0.0, np.nan, 0.2]),
        ([0.5, 0.96, np.inf], [0.0, 0.1, 0.2]),
        ([0.5, 0.96, 1.0], [0.0, 0.1]),
    ],
)
def test_upper_cp_98_rejects_invalid(x: list[float], cp: list[float]) -> None:
    with pytest.raises(ValueError):
        _upper_cp_98(x, cp)


def test_compare_csv_passes_with_tolerance_labels_empty_and_skipped(
    tmp_path: Path,
) -> None:
    exp = _write(
        tmp_path / "exp.csv",
        "section,edge,cl,elapsed_s\n0012,,1.0,0.12\n2412,sharp,0.0,0.34\n",
    )
    act = _write(
        tmp_path / "act.csv",
        "section,edge,cl,elapsed_s\n0012,,1.0000005,9.99\n2412,sharp,5e-9,8.88\n",
    )
    assert compare_csv(exp, act, ("section", "edge"), ("cl",)) == 2


@pytest.mark.parametrize(
    ("exp_val", "act_val"),
    [("1.0", "1.000002"), ("0.0", "2e-8")],
)
def test_compare_csv_rejects_numeric_tolerance(
    tmp_path: Path,
    exp_val: str,
    act_val: str,
) -> None:
    exp = _write(tmp_path / "exp.csv", f"case,cl\nbase,{exp_val}\n")
    act = _write(tmp_path / "act.csv", f"case,cl\nbase,{act_val}\n")
    with pytest.raises(ValueError, match=r"exp\.csv row 2 col 'cl'"):
        compare_csv(exp, act, ("case",), ("cl",))


@pytest.mark.parametrize(
    "actual_text",
    [
        "section,cl\n0012,bad\n",
        "section,cl\n0012,nan\n",
        "section,cl\n0012,inf\n",
        "section,cl\n0012,\n",
        "section,cl\n0012\n",
        "airfoil,cl\n0012,1.0\n",
    ],
)
def test_compare_csv_rejects_malformed_data(tmp_path: Path, actual_text: str) -> None:
    exp = _write(tmp_path / "exp.csv", "section,cl\n0012,1.0\n")
    act = _write(tmp_path / "act.csv", actual_text)
    with pytest.raises(ValueError):
        compare_csv(exp, act, ("section",), ("cl",))


def test_compare_csv_rejects_row_loss(tmp_path: Path) -> None:
    exp = _write(tmp_path / "exp.csv", "case,cl\na,1.0\nb,2.0\n")
    act = _write(tmp_path / "act.csv", "case,cl\na,1.0\n")
    with pytest.raises(ValueError, match="row count mismatch"):
        compare_csv(exp, act, ("case",), ("cl",))


@pytest.mark.parametrize(
    "actual_row",
    ["12,,1.0", "0012,sharp,1.0", "2412,,1.0"],
)
def test_compare_csv_rejects_label_mismatch(tmp_path: Path, actual_row: str) -> None:
    exp = _write(tmp_path / "exp.csv", "section,edge,cl\n0012,,1.0\n")
    act = _write(tmp_path / "act.csv", f"section,edge,cl\n{actual_row}\n")
    with pytest.raises(ValueError, match=r"row 2 col '(section|edge)'"):
        compare_csv(exp, act, ("section", "edge"), ("cl",))


def test_compare_inventory_rejects_missing_extra_and_empty(tmp_path: Path) -> None:
    exp_root = tmp_path / "exp"
    act_root = tmp_path / "act"
    _write(exp_root / "pressure.png", "png")
    _write(exp_root / "results/trailing_edge.csv", "case\na\n")
    _write(act_root / "pressure.png", "png")
    with pytest.raises(ValueError, match="inventory mismatch"):
        compare_inventory(exp_root, act_root)
    _write(act_root / "results/trailing_edge.csv", "")
    with pytest.raises(ValueError, match="empty"):
        compare_inventory(exp_root, act_root)
    _write(act_root / "results/trailing_edge.csv", "case\na\n")
    _write(act_root / "results/extra.png", "png")
    with pytest.raises(ValueError, match="inventory mismatch"):
        compare_inventory(exp_root, act_root)


def _write_joukowski_pair(
    folder: Path,
    *,
    summary_rows: list[str] | None = None,
    profile_rows: list[str] | None = None,
) -> Path:
    s_lines = [
        "spacing,n,cl_circ,cl_cp,cm_c4,cp_rms,cp_int_rms,cp_int_l1,cp_max",
        *(
            ["uniform-x,2,0.5,0.5,-0.1,0.2,0.1,0.1,0.4"]
            if summary_rows is None
            else summary_rows
        ),
    ]
    p_lines = [
        "spacing,n,panel,x,y,length,cp_num,cp_exact",
        *(
            [
                "uniform-x,2,0,0.5,0.1,0.8,1.1,1.0",
                "uniform-x,2,1,0.99,0.01,0.2,0.4,0.0",
            ]
            if profile_rows is None
            else profile_rows
        ),
    ]
    _write(folder / "joukowski.csv", "\n".join(s_lines) + "\n")
    _write(folder / "joukowski_profiles.csv", "\n".join(p_lines) + "\n")
    return folder


def test_check_joukowski_valid(tmp_path: Path) -> None:
    check_joukowski(_write_joukowski_pair(tmp_path))


def test_check_joukowski_rejects_cusp_change_with_unchanged_interior(
    tmp_path: Path,
) -> None:
    folder = _write_joukowski_pair(
        tmp_path,
        profile_rows=[
            "uniform-x,2,0,0.5,0.1,0.8,1.1,1.0",
            "uniform-x,2,1,0.99,0.01,0.2,0.5,0.0",
        ],
    )
    with pytest.raises(ValueError, match="cp_rms"):
        check_joukowski(folder)


@pytest.mark.parametrize(
    ("summary_row", "field"),
    [
        ("uniform-x,2,0.5,0.5,-0.1,0.21,0.1,0.1,0.4", "cp_rms"),
        ("uniform-x,2,0.5,0.5,-0.1,0.2,0.11,0.1,0.4", "cp_int_rms"),
        ("uniform-x,2,0.5,0.5,-0.1,0.2,0.1,0.11,0.4", "cp_int_l1"),
        ("uniform-x,2,0.5,0.5,-0.1,0.2,0.1,0.1,0.41", "cp_max"),
    ],
)
def test_check_joukowski_rejects_wrong_summary(
    tmp_path: Path, summary_row: str, field: str
) -> None:
    folder = _write_joukowski_pair(tmp_path, summary_rows=[summary_row])
    with pytest.raises(ValueError, match=field):
        check_joukowski(folder)


@pytest.mark.parametrize(
    ("summary_rows", "profile_rows"),
    [
        ([], []),
        (None, ["uniform-x,2,0,0.5,0.1,0.8,1.1,1.0"]),
        (
            None,
            [
                "uniform-x,2,0,0.5,0.1,0.8,1.1,1.0",
                "uniform-x,2,1,0.99,0.01,0.2,0.4,0.0",
                "uniform-x,2,2,0.99,0.01,0.2,0.4,0.0",
            ],
        ),
        (
            None,
            [
                "uniform-x,2,0,0.5,0.1,0.8,1.1,1.0",
                "uniform-x,2,2,0.99,0.01,0.2,0.4,0.0",
            ],
        ),
        (
            None,
            [
                "uniform-x,2,0,0.5,0.1,0.8,nan,1.0",
                "uniform-x,2,1,0.99,0.01,0.2,0.4,0.0",
            ],
        ),
        (
            None,
            [
                "uniform-x,2,0,0.5,0.1,0.0,1.1,1.0",
                "uniform-x,2,1,0.99,0.01,0.2,0.4,0.0",
            ],
        ),
        (None, ["uniform-x,2,0,0.5,0.1,0.8"]),
    ],
)
def test_check_joukowski_rejects_malformed_or_short_inputs(
    tmp_path: Path,
    summary_rows: list[str] | None,
    profile_rows: list[str] | None,
) -> None:
    folder = _write_joukowski_pair(
        tmp_path, summary_rows=summary_rows, profile_rows=profile_rows
    )
    with pytest.raises(ValueError):
        check_joukowski(folder)


def test_cross_platform_full_rms_for_uniform_x(tmp_path: Path) -> None:
    saved = _write_joukowski_pair(tmp_path / "saved")
    changed = _write_joukowski_pair(
        tmp_path / "changed",
        summary_rows=["uniform-x,2,0.5,0.5,-0.1,0.1,0.1,0.1,0.1"],
        profile_rows=[
            "uniform-x,2,0,0.5,0.1,0.8,1.1,1.0",
            "uniform-x,2,1,0.99,0.01,0.2,0.1,0.0",
        ],
    )
    with pytest.raises(ValueError, match="cp_rms expected"):
        compare_joukowski(saved, changed)
