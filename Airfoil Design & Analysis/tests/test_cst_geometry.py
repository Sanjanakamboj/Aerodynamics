import json
from dataclasses import replace

import numpy as np
import pytest

from geometry_generator import generate_parametric
from geometry_generator.cst import (
    CSTDesign,
    build_cst_design,
    check_cst_constraints,
    cst_param_bounds,
    fit_cst_seed,
)


@pytest.fixture
def de216():
    return generate_parametric(
        0.04102177925715762, 0.32303739066333453, 0.12013711416821848, name="DE 216"
    )


def test_fit_roundtrip_and_export(de216, tmp_path):
    assert de216.xu.min() < 0 and de216.xu[-1] > 1
    seed = fit_cst_seed(de216)
    assert seed.au[0] == -seed.al[0] > 0
    assert seed.te_gap == pytest.approx(0.00250450, abs=1e-8)
    assert seed.rms_error < 0.00018 and seed.max_error < 0.00042
    assert seed.le_weight == pytest.approx(0.14816, abs=1e-4)
    design = build_cst_design(seed, [seed.ref_t] + [0] * 10)
    np.testing.assert_allclose(design.au, seed.au, atol=1e-12)
    np.testing.assert_allclose(design.al, seed.al, atol=1e-12)
    ok, reason, metrics = check_cst_constraints(design)
    assert ok and reason == "ok"
    assert metrics["t_max"] == pytest.approx(0.12017047, abs=1e-7)
    assert metrics["c_max"] == pytest.approx(0.03865228, abs=1e-7)
    assert 0.29 < metrics["x_t"] < 0.31 and 0.36 < metrics["x_c"] < 0.38
    foil = design.geometry()
    clone = CSTDesign(design.name, **json.loads(json.dumps(foil.meta))).geometry()
    np.testing.assert_array_equal(clone.yu, foil.yu)
    np.testing.assert_array_equal(clone.yl, foil.yl)
    path = tmp_path / "section.dat"
    foil.export_dat(path)
    assert np.loadtxt(path, skiprows=1).shape == (399, 2)


def test_fit_invariant_to_chord_frame(de216):
    original = fit_cst_seed(de216)
    for x, y in ((de216.xu, de216.yu), (de216.xl, de216.yl)):
        x[:], y[:] = 3 + 2 * x - y, -1 + x + 2 * y
    rotated = fit_cst_seed(de216)
    np.testing.assert_allclose(rotated.au, original.au, atol=1e-7)
    np.testing.assert_allclose(rotated.al, original.al, atol=1e-7)


@pytest.mark.parametrize("target", [0.12, 0.13123, 0.14])
def test_thickness_control_includes_fixed_gap(de216, target):
    seed = fit_cst_seed(de216)
    bounds = cst_param_bounds()
    assert len(bounds) == 11 and bounds[0] == (0.12, 0.14)
    design = build_cst_design(seed, [target, 0.01, -0.02, 0.01, 0.01, 0] + [0] * 5)
    ok, _, metrics = check_cst_constraints(design)
    assert ok and metrics["t_max"] == pytest.approx(target, abs=1e-12)
    foil = design.geometry()
    assert foil.yu[-1] - foil.yl[-1] == pytest.approx(seed.te_gap)
    assert np.all(foil.yu[1:] > foil.yl[1:])


@pytest.mark.parametrize(
    ("params", "expected"),
    [
        ([0.140001] + [0] * 10, "thickness_bounds"),
        ([0.13] + [0] * 5 + [0.25] * 5, "camber_bounds"),
        ([0.13] + [0] * 5 + [-0.1, -0.1, -0.1, 0.09, 0.05], "camber_pos"),
        ([0.13, 0.2, -0.35, 0.25, -0.3, 0.25] + [0] * 5, "ripple_thickness"),
        ([0.13, 0, -0.6] + [0] * 8, "crossing"),
    ],
)
def test_invalid_shapes(de216, params, expected):
    design = build_cst_design(fit_cst_seed(de216), params)
    assert check_cst_constraints(design)[:2] == (False, expected)


def test_reject_mismatched_nose_and_gap(de216):
    seed = fit_cst_seed(de216)
    design = build_cst_design(seed, [seed.ref_t] + [0] * 10)
    assert check_cst_constraints(replace(design, al=seed.al + 0.01))[1] == "nose_coeff"
    assert check_cst_constraints(replace(design, te_gap=-0.001))[1] == "te_gap"
