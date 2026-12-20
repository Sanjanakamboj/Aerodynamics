import sys
import textwrap
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.parsing import parse_polar_file, parse_run
from uav_airfoil.xfoil_runner import PolarRunResult

SAMPLE_POLAR = textwrap.dedent(
    """\
     XFOIL         Version 6.99

     Calculated polar for: E387

     1 1 Reynolds number fixed          Mach number fixed

     xtrf =   1.000 (top)        1.000 (bottom)
    Mach =   0.000     Re =     0.200 e 6     Ncrit =   9.000

      alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr
     ------ -------- --------- --------- -------- -------- --------
      0.000   0.4037   0.00983   0.00264  -0.0832   0.7208   1.0000
      2.000   0.6206   0.01105   0.00328  -0.0820   0.6682   1.0000
      4.000   0.8360   0.01230   0.00388  -0.0803   0.6107   1.0000
    """
)


def test_parse_polar_file(tmp_path):
    p = tmp_path / "sample.polar"
    p.write_text(SAMPLE_POLAR)
    df = parse_polar_file(p)
    assert list(df.columns) == ["alpha", "CL", "CD", "CDp", "CM", "Top_Xtr", "Bot_Xtr"]
    assert len(df) == 3
    assert df.iloc[1]["alpha"] == 2.0
    assert df.iloc[1]["CL"] == pytest.approx(0.6206)


def test_parse_polar_file_missing_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        parse_polar_file(tmp_path / "nope.polar")


def test_parse_polar_file_empty_raises_valueerror(tmp_path):
    p = tmp_path / "empty.polar"
    p.write_text("nothing useful here\nno separator\n")
    with pytest.raises(ValueError):
        parse_polar_file(p)


def test_parse_run_flags_missing_alphas(tmp_path):
    p = tmp_path / "sample.polar"
    p.write_text(SAMPLE_POLAR)
    run = PolarRunResult(
        airfoil_name="e387",
        reynolds=2.0e5,
        mach=0.0,
        ncrit=9.0,
        n_panels=200,
        alphas_requested=[0.0, 2.0, 4.0, 6.0, 8.0],  # 6.0 and 8.0 not in sample data
        polar_path=p,
        stdout="",
    )
    parsed = parse_run(run)
    assert parsed.converged_alphas == [0.0, 2.0, 4.0]
    assert parsed.missing_alphas == [6.0, 8.0]
    assert parsed.convergence_fraction == pytest.approx(3 / 5)
