"""Test matched-lift arithmetic, coverage and reference checks without CFD executables."""

import hashlib
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cfd import LIFTS, REYNOLDS
from cfd import compare as comparison


def polar():
    return pd.DataFrame(
        {
            "alpha": [0.0, 1.0, 2.0],
            "cl": [0.3, 0.5, 0.7],
            "cd": [0.010, 0.014, 0.020],
            "cm": [-0.06, -0.08, -0.09],
            "converged": True,
        }
    )


def test_adjacent_interpolation_and_exact_endpoint():
    data = polar().iloc[::-1]
    assert comparison.match_polar(data, 0.4) == pytest.approx(
        {
            "alpha": 0.5,
            "cd": 0.012,
            "cm": -0.07,
            "alpha_low": 0.0,
            "alpha_high": 1.0,
        }
    )
    assert comparison.match_polar(data, 0.5) == pytest.approx(
        {
            "alpha": 1.0,
            "cd": 0.014,
            "cm": -0.08,
            "alpha_low": 1.0,
            "alpha_high": 1.0,
        }
    )
    assert comparison.match_polar(data.iloc[[1]], 0.5)["cd"] == 0.014


@pytest.mark.parametrize(
    "changes, target, why",
    [
        ({"converged": [True, False, True]}, 0.45, "unbracketed"),
        ({"cd": [0.01, np.nan, 0.02]}, 0.50, "unbracketed"),
        ({"cm": [-0.06, np.inf, -0.09]}, 0.40, "unbracketed"),
        ({"cd": [0.01, 0, 0.02]}, 0.55, "unbracketed"),
        ({}, 0.71, "unbracketed"),
        ({"cl": [0.7, 0.5, 0.3]}, 0.49, "descending"),
        ({"cl": [0.7, 0.5, 0.3]}, 0.50, "descending"),
        ({"cl": [0.3, 0.5, 0.4]}, 0.49, "ambiguous"),
        ({"cl": [0.3, 0.5, 0.5]}, 0.5, "ambiguous"),
        ({"alpha": [0, 1, 1]}, 0.5, "duplicate"),
    ],
)
def test_unsafe_matches_are_rejected(changes, target, why):
    with pytest.raises(ValueError, match=why):
        comparison.match_polar(polar().assign(**changes), target)


def test_compare_keeps_failed_and_missing_mesh_conditions():
    ref = pd.DataFrame(
        {
            "reynolds": [150_000, 200_000],
            "cl": 0.4,
            "alpha": 0.6,
            "cd": 0.010,
            "cm": -0.08,
        }
    )
    good = polar().assign(mesh="fine", reynolds=150_000)
    failed = good.assign(mesh="coarse", converged=[True, False, True])
    rows = comparison.compare(pd.concat([good, failed]), ref)
    assert len(rows) == 4
    ok = rows[rows.status == "ok"].squeeze()
    assert (ok.mesh, ok.reynolds, ok.cl) == ("fine", 150_000, 0.4)
    assert (ok.cfd_cd, ok.xfoil_cd, ok.delta_cd, ok.delta_cd_pct) == pytest.approx(
        (0.012, 0.010, 0.002, 20)
    )
    assert (ok.delta_alpha, ok.delta_cm) == pytest.approx((-0.1, 0.01))
    assert rows.status.value_counts().to_dict() == {
        "ok": 1,
        "missing_polar": 2,
        "unbracketed_cl": 1,
    }
    assert (
        rows.loc[rows.status != "ok", ["delta_cd", "cfd_cd", "alpha_low"]]
        .isna()
        .all()
        .all()
    )


def test_xfoil_uses_original_shape_and_fifteen_independent_solves(monkeypatch):
    calls = []

    def run(req, *, target_cl):
        assert (req.mach, req.n_panels, req.max_iter) == (0.044, 240, 150)
        digest = hashlib.sha256(Path(req.airfoil).read_bytes()).hexdigest()
        assert (
            digest == "efb978d6fdbf44fe50097c2b15ccebeb00bac08cc6675ba952bf75388e47a457"
        )
        calls.append((req.reynolds, target_cl))
        return pd.DataFrame(
            [
                {
                    "alpha": 1.1,
                    "CL": target_cl,
                    "CD": 0.01,
                    "CM": -0.08,
                    "Top_Xtr": 0.7,
                    "Bot_Xtr": 1.0,
                }
            ]
        )

    monkeypatch.setattr(comparison, "run_polar", run)
    ref = comparison.xfoil_reference()
    assert calls == list(product(REYNOLDS, LIFTS))
    assert list(zip(ref.reynolds, ref.cl, strict=True)) == calls
    assert ref.top_xtr.eq(0.7).all() and ref.bot_xtr.eq(1.0).all()
    polars = pd.concat(
        [
            polar().assign(mesh=mesh, reynolds=re)
            for mesh, re in product(("a", "b"), REYNOLDS)
        ]
    )
    matched = comparison.compare(polars, ref)
    assert len(matched) == 30 and matched.status.eq("ok").all()


@pytest.mark.parametrize(
    "bad",
    [pd.DataFrame(), pd.DataFrame([{"alpha": 1, "CL": 0.4, "CD": 0.01, "CM": -0.08}])],
)
def test_xfoil_never_substitutes_missing_or_mismatched_lift(monkeypatch, bad):
    monkeypatch.setattr(comparison, "run_polar", lambda req, target_cl: bad)
    with pytest.raises(RuntimeError, match="Re=150000, Cl=0.39"):
        comparison.xfoil_reference()
