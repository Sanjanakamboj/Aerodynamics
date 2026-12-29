"""Run a steady SU2 case on a unit chord with freestream speed and density set to one."""

import csv
import math
import os
import re
import shutil
import subprocess
from collections import deque


def configuration(reynolds, alpha, *, model="sst", iterations=6000, retry=False):
    if not (10_000 <= reynolds <= 10_000_000 and -10 <= alpha <= 10):
        raise ValueError("Invalid Reynolds number or angle")
    if model not in ("lm", "sst"):
        raise ValueError("Expected lm or sst")
    transition = (
        "KIND_TRANS_MODEL= LM\nLM_OPTIONS= MENTER_LANGTRY" if model == "lm" else ""
    )
    # Small force oscillations persist at high CFL in the fully turbulent sweep.
    # A retry changes pseudo-time stepping only, never the acceptance criteria.
    cfl_max = (50 if retry else 200) if model == "lm" else (12 if retry else 25)
    rad = math.radians(alpha)
    return f"""SOLVER= INC_RANS
KIND_TURB_MODEL= SST
{transition}
MATH_PROBLEM= DIRECT
RESTART_SOL= NO
INC_DENSITY_MODEL= CONSTANT
INC_ENERGY_EQUATION= NO
INC_DENSITY_INIT= 1.0
INC_NONDIM= INITIAL_VALUES
INC_VELOCITY_INIT= ({math.cos(rad):.14g}, {math.sin(rad):.14g}, 0.0)
VISCOSITY_MODEL= CONSTANT_VISCOSITY
MU_CONSTANT= {1.0 / reynolds:.14g}
FREESTREAM_TURBULENCEINTENSITY= 0.001
FREESTREAM_TURB2LAMVISCRATIO= 10.0
REF_ORIGIN_MOMENT_X= 0.25
REF_ORIGIN_MOMENT_Y= 0
REF_ORIGIN_MOMENT_Z= 0
REF_LENGTH= 1.0
REF_AREA= 1.0
MARKER_HEATFLUX= (airfoil, 0.0)
MARKER_FAR= (farfield)
MARKER_PLOTTING= (airfoil)
MARKER_MONITORING= (airfoil)
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
CFL_NUMBER= 8
CFL_ADAPT= YES
CFL_ADAPT_PARAM= (0.5, 1.4, 5.0, {cfl_max}, 0.1, 30)
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 1E-3
LINEAR_SOLVER_ITER= 5
CONV_NUM_METHOD_FLOW= FDS
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= VENKATAKRISHNAN
VENKAT_LIMITER_COEFF= 0.01
TIME_DISCRE_FLOW= EULER_IMPLICIT
CONV_NUM_METHOD_TURB= SCALAR_UPWIND
MUSCL_TURB= NO
TIME_DISCRE_TURB= EULER_IMPLICIT
ITER= {iterations}
CONV_FIELD= (RMS_PRESSURE, LIFT, DRAG, MOMENT_Z)
CONV_RESIDUAL_MINVAL= -6.0
CONV_STARTITER= 250
CONV_CAUCHY_ELEMS= 100
CONV_CAUCHY_EPS= 1E-6
MESH_FILENAME= mesh.su2
MESH_FORMAT= SU2
TABULAR_FORMAT= CSV
CONV_FILENAME= history
HISTORY_WRT_FREQ_INNER= 1
HISTORY_OUTPUT= (ITER, RMS_RES, AERO_COEFF)
SCREEN_WRT_FREQ_INNER= 100
SCREEN_OUTPUT= (INNER_ITER, RMS_PRESSURE, LIFT, DRAG, MOMENT_Z)
OUTPUT_FILES= (SURFACE_CSV, SURFACE_PARAVIEW_ASCII)
VOLUME_OUTPUT= (COORDINATES, SOLUTION, PRIMITIVE)
SURFACE_FILENAME= surface
OUTPUT_WRT_FREQ= {iterations}
"""


def wall_resolution(path):
    """SU2 writes y+ to the surface VTK, but omits it from the surface CSV."""
    text = path.read_text()
    points = int(text.split("POINT_DATA ")[1].split()[0])
    section = text.split("SCALARS Y_Plus ")[1].split("LOOKUP_TABLE default")[1]
    values = [float(s) for s in section.split("SCALARS")[0].split()]
    if len(values) != points or not all(math.isfinite(v) and v >= 0 for v in values):
        raise ValueError("Invalid wall y+")
    if not values or max(values) <= 0:
        raise ValueError("No resolved wall data")
    return max(values)


def assess(directory, reynolds):
    """Require solver termination, settled integrated forces and low flow residuals."""
    log = (directory / "run.log").read_text()
    if "Exit Success (SU2_CFD)" not in log:
        raise ValueError("Incomplete SU2 run")
    actual = re.search(r"\|\s*Reynolds Number\s*\|[^\n]*\|\s*([\d.eE+-]+)\s*\|", log)
    if not actual or float(actual[1]) != reynolds:
        raise ValueError("Incorrect Reynolds number")
    with (directory / "history.csv").open() as stream:
        reader = csv.DictReader(stream, skipinitialspace=True)
        reader.fieldnames = [key.strip() for key in reader.fieldnames]
        tail = deque(reader, maxlen=100)
    if len(tail) != 100:
        raise ValueError("Insufficient force history")
    last = int(tail[-1]["Inner_Iter"])
    if [int(row["Inner_Iter"]) for row in tail] != list(range(last - 99, last + 1)):
        raise ValueError("Discontinuous force history")
    fields = ["CL", "CD", "CMz", "rms[P]", "rms[U]", "rms[V]"]
    series = {key: [float(row[key]) for row in tail] for key in fields}
    if (
        not all(math.isfinite(v) for data in series.values() for v in data)
        or min(series["CD"]) <= 0
    ):
        raise ValueError("Nonphysical coefficient or residual")

    failures = []
    if "All convergence criteria satisfied." not in log:
        failures.append("iteration limit")
    residual = max(series[key][-1] for key in fields[3:])
    if residual > -6:
        failures.append("flow residual")
    spans = {}
    for key, limit in (("CL", 0.0005), ("CD", 0.00002), ("CMz", 0.0001)):
        span = max(series[key]) - min(series[key])
        spans[f"span_{key}"] = span
        if span > limit:
            failures.append(f"unsteady {key}")
    return {
        "converged": not failures,
        "reason": ", ".join(failures),
        "iterations": last + 1,
        "max_log_rms_flow": residual,
        "yplus_max": wall_resolution(directory / "surface.vtk"),
        "cl": series["CL"][-1],
        "cd": series["CD"][-1],
        # SU2 reports right-handed z moment. XFOIL takes nose-up as positive.
        "cm": -series["CMz"][-1],
        **spans,
    }


def _attempt(directory, mesh, reynolds, alpha, model, retry, timeout):
    settings = configuration(
        reynolds,
        alpha,
        model=model,
        iterations=9000 if model == "lm" else 7500,
        retry=retry,
    )
    (directory / "case.cfg").write_text(settings)
    local_mesh = directory / "mesh.su2"
    shutil.copyfile(mesh, local_mesh)
    try:
        with (directory / "run.log").open("w") as log:
            subprocess.run(
                [os.environ.get("SU2_CFD", "SU2_CFD"), "case.cfg"],
                cwd=directory,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
                timeout=timeout,
            )
        return assess(directory, reynolds)
    finally:
        local_mesh.unlink()


def solve(directory, mesh, reynolds, alpha, model, *, timeout=2400):
    """Retry unsettled cases once from freestream and preserve both histories."""
    first = _attempt(
        directory, mesh, reynolds, alpha, model, retry=False, timeout=timeout
    )
    if first["converged"]:
        return {**first, "attempts": 1}
    rejected = directory / "first_attempt"
    rejected.mkdir()
    for name in ("case.cfg", "history.csv", "run.log", "surface.csv", "surface.vtk"):
        (directory / name).rename(rejected / name)
    second = _attempt(
        directory, mesh, reynolds, alpha, model, retry=True, timeout=timeout
    )
    return {**second, "attempts": 2, "first_reason": first["reason"]}
