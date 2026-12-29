"""Inspect the actual SU2 file, including the nodes omitted by the Gmsh exporter."""

import json

import numpy as np
import pytest
from scipy.spatial import cKDTree

from cfd.mesh import build_mesh
from geometry_generator.cst import check_cst_constraints
from optimization.refine import RC596, REFINE_SEED, build_refinement

pytest.importorskip("gmsh")


@pytest.mark.parametrize("scale", [0.75, 1.0, 1.4])
def test_rc596_mesh(tmp_path, scale):
    output = tmp_path / "airfoil.su2"
    stats = build_mesh(output, scale)
    _checked_wall(output, stats, scale)


def _checked_wall(output, stats, scale):
    json.dumps(stats, allow_nan=False)
    assert stats["elements"] == stats["triangles"] + stats["quads"]
    assert stats["min_quality"] > 0
    assert stats["first_spacing"] == pytest.approx(4e-5 / scale)
    lines = iter(output.read_text().splitlines())

    def field(name):
        key, value = next(lines).split("=")
        assert key.strip() == name
        return value.strip()

    assert field("NDIME") == "2"
    assert int(field("NELEM")) == stats["elements"]
    elements = {5: [], 9: []}
    for _ in range(stats["elements"]):
        kind, *nodes, _idx = map(int, next(lines).split())
        elements[kind].append(nodes)

    count = int(field("NPOIN"))
    assert count == stats["nodes"]
    xy = np.array([next(lines).split()[:2] for _ in range(count)], dtype=float)
    assert np.isfinite(xy).all()
    edges = []
    for kind, width in [(5, 3), (9, 4)]:
        vertices = np.array(elements[kind])
        assert vertices.shape == (stats["triangles" if kind == 5 else "quads"], width)
        adjacent = np.roll(vertices, -1, axis=1)
        edges.append(np.stack([vertices.ravel(), adjacent.ravel()], axis=1))
        # A positive cross product at every corner also rejects concave quads.
        dx, dy = (xy[adjacent] - xy[vertices]).transpose(2, 0, 1)
        assert np.all(dx * np.roll(dy, -1, axis=1) > dy * np.roll(dx, -1, axis=1))
    edges = np.concatenate(edges)
    np.testing.assert_array_equal(np.unique(edges), np.arange(count))

    assert field("NMARK") == "2"
    markers = {}
    for _ in range(2):
        name = field("MARKER_TAG")
        n = int(field("MARKER_ELEMS"))
        markers[name] = np.array(
            [next(lines).split()[1:3] for _ in range(n)], dtype=int
        )
    assert set(markers) == {"airfoil", "farfield"}
    # A closed domain counts every interior edge twice and each marked edge once.
    all_edges = np.sort(np.vstack([edges, *markers.values()]), axis=1)
    assert np.all(np.unique(all_edges, axis=0, return_counts=True)[1] == 2)
    wall = xy[np.unique(markers["airfoil"])]
    trailing = wall[np.isclose(wall[:, 0], 1, rtol=0, atol=1e-12)]
    assert len(trailing) == round(4 * scale) + 1
    assert np.ptp(trailing[:, 1]) == pytest.approx(RC596.te_gap)
    # At the rounded nose the corner bisector is longer than the normal gap.
    distances, _ = cKDTree(xy).query(wall, k=2)
    np.testing.assert_allclose(distances[:, 1], stats["first_spacing"], rtol=2e-3)
    return wall


def test_mesh_follows_refined_camber_with_same_trailing_edge(tmp_path):
    # Change only the shared nose term. A gap check alone cannot detect a reused mesh.
    delta = 0.03
    params = [REFINE_SEED.ref_t] + [0.0] * 10 + [delta]
    candidate = build_refinement(REFINE_SEED, params, "RF test")
    assert check_cst_constraints(candidate)[0]
    assert candidate.te_gap == RC596.te_gap

    scale = 0.75
    base, refined = tmp_path / "base.su2", tmp_path / "refined.su2"
    reference_wall = _checked_wall(base, build_mesh(base, scale), scale)
    candidate_wall = _checked_wall(refined, build_mesh(refined, scale, candidate), scale)
    station = 0.15

    def ordinates(wall):
        values = []
        for sign in (1, -1):
            side = wall[(wall[:, 0] < 0.3) & (sign * wall[:, 1] > 0)]
            x, y = side[side[:, 0].argsort()].T
            values.append(np.interp(station, x, y))
        return np.array(values)

    shift = ordinates(candidate_wall) - ordinates(reference_wall)
    np.testing.assert_allclose(shift, delta * station * (1 - station) ** 5.5, atol=1e-5)
