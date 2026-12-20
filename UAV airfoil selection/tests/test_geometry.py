import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from uav_airfoil.geometry import list_available_airfoils, load_airfoil


def test_list_available_airfoils_finds_all_four_candidates():
    names = list_available_airfoils()
    for expected in ["e387", "sd7037", "s1223", "naca2412"]:
        assert expected in names


def test_load_airfoil_returns_valid_coords():
    af = load_airfoil("e387")
    assert af.name == "e387"
    assert af.coords.shape[1] == 2
    assert af.coords.shape[0] >= 20
    assert np.all(np.isfinite(af.coords))
    x = af.coords[:, 0]
    assert x.min() >= -0.01
    assert x.max() <= 1.01
    assert x.max() > 0.9  # includes trailing edge


def test_thickness_over_chord_is_physically_reasonable():
    # All four candidates are documented (docs/02) as 9-13% thick.
    for name in ["e387", "sd7037", "s1223", "naca2412"]:
        af = load_airfoil(name)
        assert 0.06 < af.thickness_over_chord < 0.16, (name, af.thickness_over_chord)


def test_load_airfoil_missing_file_raises():
    with pytest.raises(FileNotFoundError):
        load_airfoil("does_not_exist_xyz")
