"""Exercise the matched-lift decision with synthetic polars and direct XFOIL points."""

from itertools import product

import pandas as pd
import pytest

from cfd import LIFTS, REYNOLDS
from multifidelity import ANGLES, DESIGNS
from multifidelity.rank import summarize


@pytest.fixture
def inputs():
    cases, targets = [], []
    for design, re in product(DESIGNS, REYNOLDS):
        ratio = {"RC596": 1, "MF1": 0.92, "MF2": 0.995}[design]
        for cl in LIFTS:
            # XFOIL disagrees with the CFD ranking.
            drag = 0.008 if design == "MF2" else 0.010
            targets.append((design, re, cl, 10 * (cl - 0.29), drag, -0.05))
        for mesh, alpha in product(("standard", "fine"), ANGLES):
            if mesh == "fine" and re != 200_000:
                continue
            cd = ratio * (0.02 if mesh == "fine" else 0.01)
            cases.append((design, mesh, re, alpha, 0.29 + 0.1 * alpha, cd, -0.1, True))
    polars = pd.DataFrame(
        cases,
        columns=["design", "mesh", "reynolds", "alpha", "cl", "cd", "cm", "converged"],
    )
    xfoil = pd.DataFrame(
        targets, columns=["design", "reynolds", "cl", "alpha", "cd", "cm"]
    )
    return polars.iloc[::-1], xfoil


def test_mixed_gain_and_paired_fine_mesh(tmp_path, inputs):
    p, x = inputs
    mf1 = p.design == "MF1"
    p.loc[mf1 & (p.reynolds == 250_000) & (p.alpha == 3), "cd"] = 0.0102
    p.loc[mf1 & (p.mesh == "fine"), "cd"] = 0.0196
    assert summarize(tmp_path, p, x) == "MF1"
    rank = pd.read_csv(tmp_path / "ranking.csv").set_index("design")
    best = rank.loc["MF1"]
    assert best.score == pytest.approx(((14 * 0.92 + 1.02) / 15 + 1.02) / 2)
    assert best.fine_substitution_score == pytest.approx(best.score + 0.01)
    assert best.robust_win and best.selected and not best.all_points_improved
    assert best.improved_points == 14
    assert rank.loc["MF2", "small_gain"] and rank.loc["MF2", "all_points_improved"]
    assert rank.loc["MF2", "xfoil_score"] == pytest.approx(0.8)
    matched = pd.read_csv(tmp_path / "matched.csv")
    assert len(matched) == 60 and matched.status.eq("ok").all()
    assert not matched.duplicated(["design", "mesh", "reynolds", "cl"]).any()
    assert (tmp_path / "comparison.png").read_bytes().startswith(b"\x89PNG")


def test_retain_reference_when_checks_reverse_both_gains(tmp_path, inputs):
    p, x = inputs
    p.loc[(p.design == "MF1") & (p.mesh == "fine"), "cd"] = 0.024
    std = (p.design == "MF2") & (p.mesh == "standard")
    p.loc[std, "cd"] = 0.0101
    p.loc[std & p.alpha.isin([1.5, 2.5]), "cd"] = 0.008
    assert summarize(tmp_path, p, x) == "RC596"
    rank = pd.read_csv(tmp_path / "ranking.csv").set_index("design")
    assert rank.loc["MF1", "score"] < 1 < rank.loc["MF1", "fine_substitution_score"]
    assert rank.loc["MF2", "score"] < 1 < rank.loc["MF2", "subsample_score"]
    assert not rank.robust_win.any()
    assert "ranking as uncertain" in (tmp_path / "summary.md").read_text()


def test_exact_tie_never_displaces_reference(tmp_path, inputs):
    p, x = inputs
    p.loc[p.mesh == "fine", "cd"] = 0.02
    p.loc[p.mesh == "standard", "cd"] = 0.01
    assert summarize(tmp_path, p, x) == "RC596"
    rank = pd.read_csv(tmp_path / "ranking.csv")
    assert rank.score.eq(1).all() and not rank.robust_win.any()


def test_duplicate_xfoil_condition_is_invalid(tmp_path, inputs):
    p, x = inputs
    with pytest.raises(ValueError, match="XFOIL"):
        summarize(tmp_path, p, pd.concat([x, x.iloc[:1]]))


def test_missing_and_failed_angles_break_both_grids(tmp_path, inputs):
    p, x = inputs
    interior = (p.design == "MF1") & (p.alpha == 1.5)
    p.loc[interior, "converged"] = False
    p = p[~(interior & (p.reynolds == 150_000))]
    assert summarize(tmp_path, p, x) == "MF2"
    data = pd.read_csv(tmp_path / "matched.csv")
    target = data[(data.design == "MF1") & (data.cl == 0.44)]
    assert len(target) == 4 and target.status.eq("unbracketed_cl").all()
    assert target[target.mesh == "standard"].subsample_status.eq("unbracketed_cl").all()


@pytest.mark.parametrize("reference", [True, False])
def test_no_valid_comparison_writes_diagnostics(tmp_path, inputs, reference):
    p, x = inputs
    if reference:
        p.loc[(p.design == "RC596") & (p.mesh == "fine"), "converged"] = False
    else:
        p.loc[(p.design == "MF1") & (p.mesh == "fine") & (p.alpha == 3), "cm"] = 0.101
        p = p[p.design != "MF2"]
    with pytest.raises(SystemExit, match="Incomplete"):
        summarize(tmp_path, p, x)
    assert not pd.read_csv(tmp_path / "ranking.csv").selected.any()
    assert "No design selected" in (tmp_path / "summary.md").read_text()
    statuses = pd.read_csv(tmp_path / "matched.csv").status
    assert ("baseline_failed" if reference else "cm_violation") in set(statuses)
    assert (tmp_path / "comparison.png").exists()
