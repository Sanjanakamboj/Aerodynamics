import shutil

import pytest

import optimize_airfoil as cli
from aerodynamic_analysis.xfoil_runner import (
    XFOIL_BIN,
    PolarRequest,
    _build_script,
    run_polar,
)


def test_fixed_lift_changes_only_the_operating_command():
    req = PolarRequest("2412", 200000, 0.044, -4, 9, 0.25, n_panels=160, max_iter=120)
    sweep = _build_script(req, "p.txt", "f.dat")
    assert sweep.startswith("PLOP\nG F\n\nLOAD f.dat\nPPAR\nN 160\n\n\nOPER\n")
    assert sweep.endswith("ITER 120\nPACC\np.txt\n\nASEQ -4.00 9.00 0.25\nPACC\n")
    for cl in (0.0, 0.490125):
        direct = _build_script(req, "p.txt", "f.dat", target_cl=cl)
        assert direct == sweep.replace("ASEQ -4.00 9.00 0.25", f"CL {cl:g}")


@pytest.mark.parametrize("target", [float("nan"), float("inf"), -float("inf"), "0.49\nQUIT"])
def test_invalid_fixed_lift_rejected(target):
    with pytest.raises(ValueError):
        _build_script(PolarRequest("2412", 200000), "p.txt", "f.dat", target_cl=target)


@pytest.mark.skipif(not shutil.which(XFOIL_BIN), reason="XFOIL executable unavailable")
def test_xfoil_direct_cl_on_de216(tmp_path):
    from optimization.cst import DE216

    path = tmp_path / "DE216.dat"
    DE216.geometry().export_dat(path)
    req = PolarRequest(str(path), 200000, 0.044, n_panels=160)
    result = run_polar(req, timeout=20, target_cl=0.49)
    assert len(result) == 1
    point = result.iloc[0]
    assert point.CL == pytest.approx(0.49, abs=1e-4)
    assert point.CD == pytest.approx(0.00987, rel=0.05)
    assert point.CM == pytest.approx(-0.0958, abs=0.005)


@pytest.mark.parametrize("baseline", ["2412", "DE216"])
def test_cst_cli_dispatches_with_de216(tmp_path, monkeypatch, baseline):
    def fake_run(cfg, out):
        cfg.validate()
        assert (cfg.mode, cfg.baseline, cfg.de_maxiter) == ("cst", "DE216", 25)
        (out / "summary.md").write_text("CST")
        return {"winner": {"name": "CST"}}

    monkeypatch.setattr(cli.shutil, "which", lambda _: "xfoil")
    monkeypatch.setattr(cli, "run_optimization", fake_run)
    assert (
        cli.main(
            ["--mode=cst", f"--baseline={baseline}", "--de-maxiter=25", f"--output-dir={tmp_path}"]
        )
        == 0
    )


def test_cst_cli_rejects_an_unrelated_baseline(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["--mode=cst", "--baseline=0012"])
    assert exc.value.code == 2
    assert "DE216" in capsys.readouterr().err
