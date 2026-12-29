"""Keep the multipoint objective tied to the same five lifts on each mesh."""

import numpy as np
import pytest

from optimization.multipoint import score_multipoint, target_lifts


def test_five_lifts_include_the_bounds():
    assert target_lifts(0.49) == (0.39, 0.44, 0.49, 0.54, 0.59)
    assert target_lifts(0.15)[0] == 0.05
    assert target_lifts(1.4)[-1] == 1.5


def test_worst_mesh_is_chosen_separately_for_each_lift():
    reference = np.array([[0.01] * 5, [0.012] * 5])
    ratios = np.array([[0.90, 0.98, 0.95, 0.92, 0.96], [0.94, 0.92, 1.02, 0.90, 0.95]])
    result = score_multipoint(reference * ratios, reference)
    assert result["mean_ratio"] == pytest.approx(0.964)
    assert result["worst_ratio"] == pytest.approx(1.02)
    assert result["score"] == pytest.approx(0.992)
    assert not result["all_points_improved"]


@pytest.mark.parametrize("bad", [0.0, -0.01, np.nan, np.inf, None])
def test_invalid_drag_never_drops_a_point(bad):
    ref = [[0.01] * 5]
    candidate = [[0.009] * 4 + [bad]]
    with pytest.raises(ValueError):
        score_multipoint(candidate, ref)
    with pytest.raises(ValueError):
        score_multipoint(ref, candidate)


def test_missing_lift_or_mesh_cannot_be_broadcast():
    ref = [[0.01] * 5]
    for case in ([], [[0.009] * 4], ref * 2):
        with pytest.raises(ValueError):
            score_multipoint(case, ref)
