import math

import pytest

from examples import xfoil_reference as xf
from examples.validation import DATA, force_data, read_rows


def test_deck_freezes_conditions_and_saves_only_target():
    deck = xf.polar_input("NACA2412", 16.4, re=2200000, mach=0.13)
    warmup, target = deck.split("PACC\npolar.dat\n\n")
    assert "NACA 2412\nOPER\nVISC 2200000\nMACH 0.13" in warmup
    assert "N 9\nXTR 0.05 0.05\n\nITER 100" in warmup
    assert warmup.endswith("ALFA 12\n")
    assert target.startswith("ALFA 16.400\nPACC\n")
    assert "VISC" not in xf.polar_input("NACA0012", 4.2)


def test_polar_rejects_unmatched_or_invalid_points():
    polar = """XFOIL   Version 6.99
        Calculated polar for: NACA 0012
        alpha CL CD CDp CM
        1.450 0.1752 0.00000 -0.00107 -0.0020
        1.451 nan    0.00000 -0.00107 -0.0020
        1.452 0.1754 0.00000 -0.00109 -0.0021
    """
    assert xf.polar_point(polar, "NACA0012", 1.452) == (0.1754, -0.0021)
    assert xf.polar_point(polar, "NACA0012", 1.451) is None
    assert xf.polar_point(polar, "NACA0012", 1.453) is None
    with pytest.raises(ValueError):
        xf.polar_point(polar, "NACA2412", 1.45)
    with pytest.raises(ValueError):
        xf.polar_point(polar.replace("6.99", "6.98"), "NACA0012", 1.45)


def test_no_inviscid_substitution_on_viscous_failure(monkeypatch):
    def fake_solve(section, angle, **conditions):
        if conditions:
            assert conditions == {"re": 6000000, "mach": 0.15}
            return None
        return (1.7, -0.02)

    monkeypatch.setattr(xf, "solve", fake_solve)
    case = next(row for row in force_data() if row["series"] == "ladson120")
    result = xf.reference_row(case)
    assert result["viscous_status"] == "failed"
    assert result["cl_viscous"] is result["cm_viscous"] is None
    assert result["cl_xfoil"] == 1.7


def test_reference_coverage_and_status():
    references = read_rows(DATA / "xfoil" / "reference.csv")
    expected = {(r["series"], r["section"], r["alpha_deg"]) for r in force_data()}
    assert len(references) == len(expected) == 78
    for row in references:
        expected.remove((row["series"], row["section"], float(row["alpha_deg"])))
        assert all(math.isfinite(float(row[k])) for k in ("cl_xfoil", "cm_xfoil"))
        status = row["viscous_status"]
        if row["series"] in ("ladson120", "wsu"):
            assert status in ("ok", "failed")
        else:
            assert status == "not_requested"
        for field in ("cl_viscous", "cm_viscous"):
            if status == "ok":
                assert math.isfinite(float(row[field]))
            else:
                assert row[field] == ""
