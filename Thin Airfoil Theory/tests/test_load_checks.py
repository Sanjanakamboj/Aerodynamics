"""Independent pressure integration checks for the undeformed aft section."""

import numpy as np
import pytest

from airfoil_panel import Joukowski
from examples.load_checks import hinge_benchmark, joukowski_aft_loads


def test_full_chord_quadrature_recovers_blasius_moment():
    foil = Joukowski()
    cl, _, cm_c4 = foil.loads(5.0)
    cy = cl * np.cos(np.deg2rad(5.0))
    np.testing.assert_allclose(
        joukowski_aft_loads(foil, 0.0, 5.0), [cy, cm_c4 - 0.25 * cy], rtol=0, atol=1e-12
    )


def test_hinge_quadrature_at_three_quarter_chord():
    cy, ch = joukowski_aft_loads(Joukowski(), 0.75, 5.0)
    assert cy == pytest.approx(0.0270305818469945, abs=1e-12)
    assert ch == pytest.approx(-0.04058365966656, abs=1e-12)
    with pytest.raises(ValueError):
        joukowski_aft_loads(Joukowski(), 1.0, 5.0)


def test_joukowski_hinge_refinement():
    rows = hinge_benchmark()
    assert len(rows) == 15
    for h in (0.70, 0.75, 0.80):
        group = [r for r in rows if r["h"] == h]
        assert [r["n_panels"] for r in group] == [80, 160, 320, 640, 1280]
        for key, limit in (("cy", 0.00013), ("ch", 0.00032)):
            error = [abs(r[f"{key}_panel"] - r[f"{key}_exact"]) for r in group]
            assert [r[f"err_{key}"] for r in group] == pytest.approx(error)
            assert np.all(np.diff(error) < 0)
            assert error[-1] < limit
