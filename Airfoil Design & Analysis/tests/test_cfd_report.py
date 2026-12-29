"""Check the report with synthetic SU2 sweeps and known drag differences."""

import numpy as np
import pandas as pd
from matplotlib.image import imread

from cfd.compare import compare
from cfd.report import _plot, write_report


def _sample(model="sst", mesh="standard", re=200_000, drag=0.012, failed=()):
    ref = pd.DataFrame(
        {
            "reynolds": re,
            "cl": [0.44, 0.49, 0.54],
            "alpha": [0, 1, 2],
            "cd": 0.01,
            "cm": -0.08,
        }
    )
    polar = ref.assign(
        model=model,
        mesh=mesh,
        alpha=ref.alpha - 0.1,
        cd=drag,
        cm=-0.079,
        converged=~ref.index.isin(failed),
        yplus_max=[0.25, 0.51, np.nan],
    )
    matched = compare(polar, ref).assign(model=model)
    return ref, polar, matched


def test_reports_paired_mesh_sensitivity_and_separate_model_coverage(tmp_path):
    ref, sst, primary = _sample()
    second, sst2, primary2 = _sample(re=150_000)
    _, fine, refined = _sample(mesh="fine", drag=0.011, failed=(1,))
    _, lm, transition = _sample(model="lm", drag=0.009, failed=(0, 1, 2))
    write_report(
        tmp_path,
        pd.concat([sst, sst2, fine, lm]),
        pd.concat([ref, second]),
        pd.concat([primary, primary2, refined, transition]),
    )
    report = (tmp_path / "summary.md").read_text()
    assert "**6/6** lift targets" in report
    assert "**4/12** SU2 angle cases" in report
    assert "| SST fine | 200,000 | 2/3 | 1/3 | 0.51 | +0.001000 | +10.00 |" in report
    assert "| SST + LM standard | 200,000 | 0/3 | 3/3 | 0.51 | — | — |" in report
    assert "| 200,000 | 2/3 | -0.001000 | 0.001000 | 8.33% |" in report
    assert "0.010000 | 0.012000 | +0.002000 | +20.00 | 1.000 / 0.900 (-0.100)" in report
    assert "-0.08000 / -0.07900 (+0.00100)" in report
    assert report.count("unbracketed_cl") == 4
    assert "SST fine | 150,000" not in report
    assert imread(tmp_path / "comparison.png").shape[0] > 500


def test_no_numeric_claims_when_all_angles_failed(tmp_path):
    ref, polar, matched = _sample(failed=(0, 1, 2))
    _, fine, refined = _sample(mesh="fine", failed=(0, 1, 2))
    polars = pd.concat([polar, fine]).assign(yplus_max=None, reason="missing result")
    write_report(tmp_path, polars, ref, pd.concat([matched, refined]))
    report = (tmp_path / "summary.md").read_text()
    assert "**0/3** lift targets" in report
    assert "6 × missing result" in report
    assert "| 200,000 | 0/3 | — | — | — |" in report
    assert "nan" not in report.lower()


def test_plot_leaves_gaps_for_failed_lift_targets():
    ref, _, matched = _sample(failed=(1,))
    _, _, lm = _sample(model="lm", failed=(0, 1, 2))
    fig = _plot(ref.iloc[::-1], pd.concat([matched, lm]))
    xfoil, sst = fig.axes[0].lines
    np.testing.assert_allclose(xfoil.get_xdata(), ref.cl)
    np.testing.assert_allclose(sst.get_ydata(), [0.012, np.nan, 0.012])
