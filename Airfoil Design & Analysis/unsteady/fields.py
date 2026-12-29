"""Sample actual SU2 volume velocities in axes aligned with the freestream."""

from hashlib import sha256

import numpy as np
from matplotlib.tri import Triangulation
from scipy.sparse import csr_matrix

from .solver import rotation


def _parts(path):
    # SU2 8.6 legacy ASCII output, including mixed triangle/quadrilateral grids.
    raw = path.read_bytes()
    header, sep, rest = raw.partition(b"POINTS ")
    if not sep or b"ASCII" not in header or b"UNSTRUCTURED_GRID" not in header:
        raise ValueError(f"Expected SU2 ASCII VTK in {path}")
    grid, sep, fields = rest.partition(b"POINT_DATA ")
    if not sep:
        raise ValueError("Missing point data")
    n = int(grid.split(None, 1)[0])
    if int(fields.split(None, 1)[0]) != n:
        raise ValueError("Velocity point count mismatch")
    _, sep, vector = fields.partition(b"VECTORS Velocity ")
    if not sep:
        raise ValueError("Missing SU2 velocity vector")
    data = vector.split(b"\n", 1)[1].split(b"SCALARS", 1)[0]
    v = np.fromstring(data, sep=" ").reshape(n, 3)
    if not np.isfinite(v).all() or np.any(v[:, 2] != 0):
        raise ValueError("Expected finite 2D flow")
    return grid, v[:, :2].copy()


def _geometry(grid):
    points, rest = grid.split(b"CELLS ", 1)
    cells, types = rest.split(b"CELL_TYPES ", 1)
    xy = np.fromstring(points.split(b"\n", 1)[1], sep=" ").reshape(-1, 3)[:, :2]
    count, size = map(int, cells.split(b"\n", 1)[0].split())
    cell = np.fromstring(types, sep=" ", dtype=int)
    ids = np.fromstring(cells.split(b"\n", 1)[1], sep=" ", dtype=int)
    if (
        len(ids) != size
        or cell.size != count + 1
        or cell[0] != count
        or not np.isin(cell[1:], [5, 9]).all()
    ):
        raise ValueError("Expected VTK triangles and quads")
    quad = cell[1:] == 9
    starts = np.r_[0, np.cumsum(4 + quad)]
    if starts[-1] != size or not np.array_equal(ids[starts[:-1]], 3 + quad):
        raise ValueError("Inconsistent connectivity")
    first = ids[starts[:-1, None] + [1, 2, 3]]
    second = ids[starts[:-1][quad, None] + [1, 3, 4]]
    tri = np.vstack([first, second])
    if tri.min() < 0 or tri.max() >= len(xy):
        raise ValueError("Invalid vertex index")
    return xy, tri


def _weights(xy, tri, targets):
    # Preserve the hole in the grid by using the original cells. Delaunay
    # triangulation of the point cloud would join both sides of the foil.
    cells = Triangulation(*xy.T, tri).get_trifinder()(*targets.T)
    rows = np.flatnonzero(cells >= 0)
    indices = tri[cells[rows]]
    a, b, c = xy[indices].transpose(1, 0, 2)
    sides = np.stack((b - a, c - a), axis=-1)
    bc = np.linalg.solve(sides, (targets[rows] - a)[..., None])[..., 0]
    weights = np.column_stack((1 - bc.sum(axis=1), bc))
    matrix = csr_matrix(
        (weights.ravel(), (np.repeat(rows, 3), indices.ravel())),
        shape=(len(targets), len(xy)),
    )
    return matrix, cells < 0


def vorticity(u, v, x, y):
    """Dimensionless signed spanwise curl. NaNs also mask stencils crossing the wall."""
    result = np.gradient(v, x, axis=1) - np.gradient(u, y, axis=0)
    result[~np.isfinite(u + v)] = np.nan
    return result


def sample(folder, indices, angle, out):
    """Rasterize late frames only. Store three velocity fields for an independent check."""
    x = np.linspace(-0.28, 2.8, 771)
    y = np.linspace(-0.765, 0.445, 304)
    transform = rotation(angle)
    # Measure cross-flow at two sites along the freestream from the TE.
    probes = np.array([1.0, 0.0]) @ transform + [[0.25, 0.0], [0.60, 0.0]]
    gridpoints = np.stack(np.meshgrid(x, y), axis=-1).reshape(-1, 2)
    targets = np.vstack([gridpoints, probes])
    frames = np.empty((len(indices), len(y), len(x)), dtype=np.float32)
    transverse = np.empty((len(indices), 2))
    for i, k in enumerate(indices):
        grid, velocity = _parts(folder / f"field_{k:05d}.vtk")
        if i == 0:
            identity = sha256(grid).digest()
            xy, tri = _geometry(grid)
            matrix, mask = _weights(xy @ transform, tri, targets)
            if mask[-2:].any():
                raise ValueError("Probe outside the flow grid")
        elif sha256(grid).digest() != identity:
            raise ValueError("Moving mesh in fixed-airfoil case")
        sampled = matrix @ (velocity @ transform)
        sampled[mask] = np.nan
        transverse[i] = sampled[-2:, 1]
        u, v = sampled[:-2].reshape(len(y), len(x), 2).transpose(2, 0, 1)
        frames[i] = vorticity(u, v, x, y)
        if i in (0, len(indices) // 2, len(indices) - 1):
            np.savez_compressed(
                out / f"velocity_{k:05d}.npz",
                x=x,
                y=y,
                u=u.astype("f4"),
                v=v.astype("f4"),
                omega=frames[i],
                probes=probes,
                crossflow=transverse[i],
            )
    return x, y, frames, transverse
