"""Check active SU2 transition transport and preserve its original nodal fields."""

import numpy as np

LM_LOG = "Initialize Jacobian structure (LM transition model)."
LM_RESIDUALS = ("rms[LM_1]", "rms[LM_2]")
LM_FIELDS = ("LM_gamma", "LM_Re_t", "LM_gamma_eff")


def _transition_snapshot(path):
    """Read the legacy ASCII point fields in the original airfoil coordinates."""
    header, _, grid = path.read_bytes().partition(b"POINTS ")
    mesh, _, data = grid.partition(b"POINT_DATA ")
    if b"ASCII" not in header or b"UNSTRUCTURED_GRID" not in header or not data:
        raise ValueError(f"Missing SU2 ASCII point data in {path}")
    count = int(data.split(None, 1)[0])
    if count < 1 or int(mesh.split(None, 1)[0]) != count:
        raise ValueError("Transition point count mismatch")
    coordinates = mesh.partition(b"\n")[2].partition(b"CELLS ")[0]
    xyz = np.fromstring(coordinates, sep=" ").reshape(count, 3)
    if not np.isfinite(xyz).all() or np.any(xyz[:, 2] != 0):
        raise ValueError("Expected finite 2D coordinates")

    fields = {}
    for name in LM_FIELDS:
        marker = f"SCALARS {name} ".encode()
        if data.count(marker) != 1:
            raise ValueError(f"Missing or duplicate {name}")
        spec, table, values = data.partition(marker)[2].split(b"\n", 2)
        if spec.split()[-1] != b"1" or table.strip() != b"LOOKUP_TABLE default":
            raise ValueError(f"Invalid scalar header for {name}")
        values = values.partition(b"SCALARS ")[0].partition(b"VECTORS ")[0]
        field = np.fromstring(values, sep=" ")
        if field.size != count or not np.isfinite(field).all() or np.ptp(field) == 0:
            raise ValueError(f"Invalid or uniform transition field {name}")
        fields[name] = field
    return xyz[:, :2], fields


def validate_lm(folder, out, indices, history):
    """Check LM diagnostics separately from the pressure and velocity residuals."""
    if LM_LOG not in (folder / "run.log").read_text():
        raise ValueError("Missing LM activation in SU2 log")
    if history.empty or not set(LM_RESIDUALS).issubset(history.columns):
        raise ValueError("Missing LM residuals")
    rms = history[list(LM_RESIDUALS)].to_numpy(dtype=float)
    if not np.isfinite(rms).all():
        raise ValueError("Nonfinite LM residuals")
    if len(indices) < 3 or np.any(np.diff(indices) <= 0):
        raise ValueError("Expected at least three ordered transition frames")

    selected = (indices[0], indices[len(indices) // 2], indices[-1])
    snapshots = [_transition_snapshot(folder / f"field_{k:05d}.vtk") for k in selected]
    if any(not np.array_equal(xy, snapshots[0][0]) for xy, _ in snapshots[1:]):
        raise ValueError("Transition frames use different grids")
    for k, (xy, fields) in zip(selected, snapshots, strict=True):
        np.savez_compressed(out / f"transition_{k:05d}.npz", xy=xy, **fields)
    return {
        "lm_snapshots": len(selected),
        "lm_1_max_log_rms": float(rms[:, 0].max()),
        "lm_2_max_log_rms": float(rms[:, 1].max()),
    }
