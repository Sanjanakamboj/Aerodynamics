"""Generate a mixed-element SU2 mesh around a supplied section, defaulting to RC 596."""

from pathlib import Path

import numpy as np

from optimization.refine import RC596


def _domain(model, scale, design):
    geo, mesh = model.geo, model.mesh
    foil = design.geometry()
    x = np.r_[foil.xu[::-1], foil.xl[1:]]
    y = np.r_[foil.yu[::-1], foil.yl[1:]]
    pts = [geo.addPoint(a, b, 0, 0.0035 / scale) for a, b in zip(x, y, strict=True)]
    nose = len(foil.xu) - 1
    wall = [
        geo.addSpline(pts[: nose + 1]),
        geo.addSpline(pts[nose:]),
        geo.addLine(pts[-1], pts[0]),  # Retain the finite trailing-edge base.
    ]
    inner = geo.addCurveLoop(wall)
    corners = [(-20, -20), (30, -20), (30, 20), (-20, 20)]
    outer = [geo.addPoint(a, b, 0, 1.5 / scale) for a, b in corners]
    far = [geo.addLine(outer[i], outer[(i + 1) % 4]) for i in range(4)]
    surface = geo.addPlaneSurface([geo.addCurveLoop(far), inner])
    geo.synchronize()
    for side in wall[:2]:
        mesh.setTransfiniteCurve(side, round(200 * scale) + 1, "Bump", 0.075)
    mesh.setTransfiniteCurve(wall[2], round(4 * scale) + 1)
    model.addPhysicalGroup(1, wall, name="airfoil")
    model.addPhysicalGroup(1, far, name="farfield")
    model.addPhysicalGroup(2, [surface], name="fluid")
    return wall, [pts[0], pts[-1]]


def _fields(field, wall, corners, scale, spacing):
    def add(kind, **options):
        tag = field.add(kind)
        for key, value in options.items():
            field.setNumber(tag, key, value)
        return tag

    layer = add(
        "BoundaryLayer",
        Size=spacing,
        SizeFar=0.005 / scale,
        Thickness=0.02,
        Ratio=1 + 0.12 / scale,
        Quads=1,
    )
    field.setNumbers(layer, "CurvesList", wall)
    field.setNumbers(layer, "FanPointsList", corners)
    field.setNumbers(layer, "FanPointsSizesList", [round(10 * scale)] * 2)
    field.setAsBoundaryLayer(layer)

    # Blend nested wake regions into the far field without abrupt size jumps.
    boxes = [
        add(
            "Box",
            XMin=1,
            XMax=end,
            YMin=-width,
            YMax=width,
            Thickness=6,
            VIn=size / scale,
            VOut=1.5 / scale,
        )
        for end, width, size in [(2, 0.035, 0.005), (1.05, 0.003, 0.0014)]
    ]
    background = field.add("Min")
    field.setNumbers(background, "FieldsList", boxes)
    field.setAsBackgroundMesh(background)


def _quality(mesh):
    types, tags, connectivity = mesh.getElements(2)
    counts = {int(kind): len(ids) for kind, ids in zip(types, tags, strict=True)}
    if set(counts) != {2, 3}:
        raise ValueError("Expected both triangles and near-wall quadrilaterals")
    quality = mesh.getElementQualities(np.concatenate(tags), "minSICN")
    if not np.isfinite(quality).all() or quality.min() <= 0:
        raise ValueError("Inverted or degenerate element in the fluid mesh")
    return {
        "nodes": int(np.unique(np.concatenate(connectivity)).size),
        "elements": sum(counts.values()),
        "triangles": counts[2],
        "quads": counts[3],
        "min_quality": float(quality.min()),
    }


def build_mesh(path, scale=1.0, design=RC596):
    """Write a unit-chord mesh. Increasing scale refines the surface, layers and wake."""
    path = Path(path)
    if path.suffix != ".su2" or not np.isfinite(scale) or scale < 0.5:
        raise ValueError("Expected a .su2 path and a finite mesh scale of at least 0.5")
    import gmsh

    if gmsh.isInitialized():
        raise RuntimeError("Mesh generation requires a separate Gmsh session")
    spacing = 4e-5 / scale
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.Reproducible", 1)
        gmsh.option.setNumber("Mesh.RandomSeed", 1)
        gmsh.option.setNumber("Mesh.Algorithm", 5)
        gmsh.model.add(design.name)
        wall, corners = _domain(gmsh.model, scale, design)
        mesh = gmsh.model.mesh
        _fields(mesh.field, wall, corners, scale, spacing)
        mesh.generate(2)
        stats = _quality(mesh)
        # Only nodes belonging to physical elements are included in SU2 output.
        # The other spline control points have no volume connectivity.
        path.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(path))
        return {**stats, "scale": float(scale), "first_spacing": float(spacing)}
    finally:
        gmsh.finalize()
