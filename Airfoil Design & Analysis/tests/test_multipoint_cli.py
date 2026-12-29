from dataclasses import replace

import pytest

import optimize_airfoil as cli
from optimization import multipoint
from optimization.search import OptimizationConfig

MULTIPOINT = OptimizationConfig(mode="multipoint", baseline="CST638")


@pytest.mark.parametrize("baseline", [None, "2412", "CST638"])
def test_multipoint_cli_reference_and_budget(tmp_path, monkeypatch, baseline):
    def fake_run(cfg, out, runner):
        assert cfg == replace(MULTIPOINT, de_maxiter=60)
        assert callable(runner)
        (out / "summary.md").write_text("Multipoint")
        return {"winner": {"name": "CST 638"}}

    monkeypatch.setattr(cli.shutil, "which", lambda _: "xfoil")
    monkeypatch.setattr(multipoint, "run_multipoint_optimization", fake_run)
    args = ["--mode=multipoint", "--de-maxiter=60", f"--output-dir={tmp_path}"]
    if baseline is not None:
        args.append(f"--baseline={baseline}")
    assert cli.main(args) == 0


@pytest.mark.parametrize("baseline", ["DE216", "0012"])
def test_multipoint_cli_rejects_other_references(capsys, baseline):
    with pytest.raises(SystemExit) as exc:
        cli.main(["--mode=multipoint", f"--baseline={baseline}"])
    assert exc.value.code == 2
    assert "CST638" in capsys.readouterr().err


def test_config_requires_explicit_multipoint_reference():
    with pytest.raises(ValueError, match="CST638"):
        OptimizationConfig(mode="multipoint").validate()


@pytest.mark.parametrize(
    "center, targets",
    [(0.15, (0.05, 0.10, 0.15, 0.20, 0.25)), (1.40, (1.30, 1.35, 1.40, 1.45, 1.50))],
)
def test_multipoint_center_endpoints(center, targets):
    replace(MULTIPOINT, target_cl=center, de_maxiter=1).validate()
    assert multipoint.target_lifts(center) == targets


@pytest.mark.parametrize(
    "changes",
    [
        {"target_cl": 0.14999},
        {"target_cl": 1.40001},
        {"target_cl": float("nan")},
        {"de_maxiter": 0},
        {"de_maxiter": 61},
    ],
)
def test_multipoint_limits(changes):
    with pytest.raises(ValueError):
        replace(MULTIPOINT, **changes).validate()


@pytest.mark.parametrize("mode", ["grid", "de", "both", "cst"])
def test_single_point_modes_keep_existing_limits(mode):
    cfg = OptimizationConfig(mode=mode, baseline="DE216" if mode == "cst" else "2412")
    for cl in (0.05, 1.5):
        replace(cfg, target_cl=cl, de_maxiter=25).validate()
    with pytest.raises(ValueError, match="de_maxiter"):
        replace(cfg, de_maxiter=26).validate()
