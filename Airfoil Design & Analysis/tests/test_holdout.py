import json
from itertools import product
from pathlib import Path
from subprocess import TimeoutExpired

import pandas as pd
import pytest

from optimization.holdout import extra_conditions, run_holdout
from optimization.multipoint import CST638, MP1227
from optimization.search import OptimizationConfig

RE = (150000, 200000, 250000)
LIFTS = (0.39, 0.44, 0.49, 0.54, 0.59)


def test_holdout_grid_has_only_new_conditions():
    conditions = extra_conditions(RE, LIFTS)
    dense = product((*RE, 175000, 225000), (*LIFTS, 0.415, 0.465, 0.515, 0.565))
    assert conditions == sorted(set(dense) - set(product(RE, LIFTS)))
    assert len(conditions) == 30
    uneven = extra_conditions((100000, 200003, 400000), (0.1, 0.2, 0.4, 0.6, 0.9))
    assert (150002, 0.15) in uneven and (300002, 0.75) in uneven


@pytest.mark.parametrize(
    "reynolds, lifts",
    [
        (RE[:2], LIFTS),
        (RE, LIFTS[:4]),
        ((150000, 150001, 250000), LIFTS),
        ((150000, 200000.1, 250000), LIFTS),
        (RE, (0.4, 0.4, 0.5, 0.6, 0.7)),
        (RE, (*LIFTS[:4], float("nan"))),
    ],
)
def test_holdout_rejects_invalid_grids(reynolds, lifts):
    with pytest.raises(ValueError):
        extra_conditions(reynolds, lifts)


def test_holdout_isolated_calls_and_pairwise_feasibility():
    conditions = extra_conditions(RE, LIFTS)
    calls = []
    cfg = OptimizationConfig(max_abs_cm=0.09)

    def runner(req, timeout, *, target_cl):
        path = Path(req.airfoil)
        name = path.read_text().splitlines()[0]
        assert req.n_panels == 240 and req.mach == cfg.mach
        i = conditions.index((req.reynolds, target_cl))
        calls.append((name, i, path))
        trial = name == MP1227.name
        if i == 3 and not trial:
            raise TimeoutExpired("xfoil", timeout)
        if i == 4:
            return pd.DataFrame()
        cd = {0: 0.009, 1: 0.011}.get(i, 0.01) if trial else 0.01
        cm = -0.095 if trial and i == 2 else -0.08
        return pd.DataFrame([{"alpha": 1.0, "CL": target_cl, "CD": cd, "CM": cm}])

    result = run_holdout(CST638, MP1227, cfg, runner, RE, LIFTS)
    assert len(calls) == len({path for _, _, path in calls}) == 60
    assert {(name, i) for name, i, _ in calls} == set(
        product([CST638.name, MP1227.name], range(30))
    )
    assert not any(path.exists() for _, _, path in calls)
    assert (result["baseline"], result["candidate"], result["panels"]) == (
        "CST 638",
        "MP 1227",
        240,
    )
    assert result["counts"] == {
        "total": 30,
        "compared": 27,
        "candidate_wins": 1,
        "baseline_wins": 1,
        "ties": 25,
        "missing": 3,
    }
    rows = result["rows"]
    assert [(r["reynolds"], r["cl"]) for r in rows] == conditions
    assert rows[0]["reduction_pct"] == pytest.approx(10)
    assert rows[1]["reduction_pct"] == pytest.approx(-10)
    assert rows[2]["candidate_reason"] == "cm_limit" and rows[2]["candidate_cd"] is None
    assert rows[2]["baseline_cd"] == 0.01
    assert rows[3]["baseline_reason"] == "timeout" and rows[3]["candidate_cm"] == -0.08
    assert rows[4]["candidate_reason"] == rows[4]["baseline_reason"] == "no_cl_solution"
    assert all(r["reduction_pct"] is None and r["outcome"] == "missing" for r in rows[2:5])
    assert rows[5]["outcome"] == "tie" and rows[5]["reduction_pct"] == 0
    json.dumps(result, allow_nan=False)
