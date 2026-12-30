"""Configure SU2 dual-time SST and retain a broad wake on the RC 596 grid."""

import json
import math
import os
import shutil
import subprocess

import numpy as np

from cfd import digest
from cfd.mesh import _domain, _fields, _quality
from cfd.solver import configuration
from optimization.refine import RC596

from . import DT, RE, STEPS, STRIDE, SUPPORTED_ANGLES


def build_config(angle, steps=STEPS, dt=DT, stride=STRIDE, *, model="sst"):
    if angle not in SUPPORTED_ANGLES or steps < 2 or not 0 < dt <= 0.05 or stride < 1:
        raise ValueError("Invalid unsteady case")
    # Reuse the steady model selection, units and spatial methods.
    # Replace its steady controls and velocity together, without relaxing
    # the steady workflow's limits on angle or its convergence criteria.
    cfg = dict(
        line.split("= ", 1)
        for line in configuration(RE, 0, model=model).splitlines()
        if "= " in line
    )
    for key in (
        "ITER",
        "CONV_CAUCHY_ELEMS",
        "CONV_CAUCHY_EPS",
        "CFL_ADAPT_PARAM",
        "SURFACE_FILENAME",
    ):
        del cfg[key]
    a = math.radians(angle)
    cfg.update(
        INC_VELOCITY_INIT=f"({math.cos(a):.14g}, {math.sin(a):.14g}, 0.0)",
        TIME_DOMAIN="YES",
        TIME_MARCHING="DUAL_TIME_STEPPING-2ND_ORDER",
        TIME_STEP=dt,
        TIME_ITER=steps,
        # SU2 defaults to a separate one-second limit. Stop by step count.
        MAX_TIME=f"{(steps + 2) * dt:.12g}",
        INNER_ITER=40,
        CFL_NUMBER=100,
        CFL_ADAPT="NO",
        CONV_STARTITER=12,
        CONV_FIELD="(RMS_PRESSURE, RMS_VELOCITY-X, RMS_VELOCITY-Y)",
        CONV_RESIDUAL_MINVAL=-6.5,
        SCREEN_OUTPUT="(TIME_ITER, INNER_ITER, RMS_PRESSURE, LIFT, DRAG)",
        OUTPUT_FILES="(PARAVIEW_ASCII)",
        VOLUME_OUTPUT="(COORDINATES, SOLUTION)",
        VOLUME_FILENAME="field",
        OUTPUT_WRT_FREQ=stride,
    )
    if model == "lm":
        # Give the two extra transport equations more pseudo-time iterations.
        # The physical time step and the pressure/velocity targets stay fixed.
        cfg.update(
            INNER_ITER=80,
            CONV_STARTITER=19,
            VOLUME_OUTPUT="(COORDINATES, SOLUTION, INTERMITTENCY_EFF)",
        )
    return "".join(f"{key}= {value}\n" for key, value in cfg.items())


def build_mesh(path, scale=0.8):
    """Keep the Phase 7 layers and trailing-edge sizing, with added shear-layer resolution."""
    import gmsh

    if gmsh.isInitialized():
        raise RuntimeError("Use a separate Gmsh session")
    gmsh.initialize(readConfigFiles=False)
    try:
        for option, value in [
            ("General.Terminal", 0),
            ("General.NumThreads", 1),
            ("Mesh.Reproducible", 1),
            ("Mesh.RandomSeed", 1),
            ("Mesh.Algorithm", 5),
        ]:
            gmsh.option.setNumber(option, value)
        gmsh.model.add(RC596.name)
        mesh = gmsh.model.mesh
        wall, corners = _domain(gmsh.model, scale, RC596)
        field = mesh.field
        spacing = 4e-5 / scale
        _fields(field, wall, corners, scale, spacing)
        fields = [tag for tag in field.list() if field.getType(tag) == "Min"]
        if len(fields) != 1:
            raise ValueError("Expected the RC 596 background field")
        # Same mesh for all angles. Include the separated upper shear layer
        # and the sloping wake through 20 degrees, retaining the near-TE slot.
        for x0, x1, y0, y1, size in [
            (-0.05, 1.50, -0.12, 0.42, 0.010),
            (0.90, 2.85, -0.21, 0.87, 0.016),
        ]:
            box = field.add("Box")
            for key, value in {
                "XMin": x0,
                "XMax": x1,
                "YMin": y0,
                "YMax": y1,
                "VIn": size / scale,
                "VOut": 1.5 / scale,
                "Thickness": 5,
            }.items():
                field.setNumber(box, key, value)
            fields.append(box)
        background = field.add("Min")
        field.setNumbers(background, "FieldsList", fields)
        field.setAsBackgroundMesh(background)
        mesh.generate(2)
        stats = _quality(mesh)
        gmsh.write(str(path))
        return {
            **stats,
            "scale": scale,
            "first_spacing": spacing,
            "mesh_sha256": digest(path),
        }
    finally:
        gmsh.finalize()


def section(angle):
    foil = RC596.geometry()
    points = np.column_stack(
        (np.r_[foil.xu[::-1], foil.xl[1:]], np.r_[foil.yu[::-1], foil.yl[1:]])
    )
    return points @ rotation(angle)


def rotation(angle):
    a = math.radians(angle)
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


def prepare_mesh(grid):
    """Generate one shared mesh so all angles use identical connectivity."""
    grid.mkdir(parents=True, exist_ok=False)
    stats = build_mesh(grid / "mesh.su2")
    RC596.geometry().export_dat(grid / "RC596.dat")
    stats["section_sha256"] = digest(grid / "RC596.dat")
    (grid / "mesh.json").write_text(json.dumps(stats, allow_nan=False) + "\n")


def copy_mesh(grid, folder):
    stats = json.loads((grid / "mesh.json").read_text())
    if stats.pop("section_sha256") != digest(folder / "RC596.dat") or stats[
        "mesh_sha256"
    ] != digest(grid / "mesh.su2"):
        raise ValueError("Inconsistent RC 596 mesh or section")
    shutil.copyfile(grid / "mesh.su2", folder / "mesh.su2")
    return stats


def solve(folder, angle, steps=STEPS, dt=DT, stride=STRIDE, *, grid, model="sst"):
    folder.mkdir(parents=True, exist_ok=False)
    cfg = build_config(angle, steps, dt, stride, model=model)
    (folder / "case.cfg").write_text(cfg)
    RC596.geometry().export_dat(folder / "RC596.dat")
    stats = copy_mesh(grid, folder)
    print(
        f"Starting {model} at {angle} degrees, {stats}, {steps} physical steps",
        flush=True,
    )
    with (folder / "run.log").open("w") as log:
        subprocess.run(
            [
                os.environ.get("SU2_CFD", "SU2_CFD"),
                "-t",
                os.environ.get("OMP_NUM_THREADS", "1"),
                "case.cfg",
            ],
            cwd=folder,
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            timeout=4 * 3600,
        )
    text = (folder / "run.log").read_text()
    if (
        "Exit Success (SU2_CFD)" not in text
        or "dual time stepping strategy (second order in time)" not in text
    ):
        raise ValueError("Missing second-order dual-time SU2 run")
    return stats
