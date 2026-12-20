#!/usr/bin/env python3
"""Standalone MCP server: airfoil geometry generation and XFoil aerodynamic analysis.

Wraps the Airfoil Design & Analysis project (github.com/Sanjanakamboj/Aerodynamics)
over stdio. Exposes five tools:

  * ``airfoil_get_geometry``        - fetch/generate an airfoil and return its
                                      geometric properties (thickness, camber,
                                      leading-edge radius, trailing-edge angle,
                                      cross-sectional area).
  * ``airfoil_run_polar``           - run an XFoil polar sweep (alpha vs. CL/CD/CM)
                                      and return the sweep plus performance
                                      metrics (CLmax, CDmin, max L/D, stall angle,
                                      zero-lift angle, lift-curve slope, CM0).
  * ``airfoil_get_cp_distribution`` - run XFoil at a single angle of attack and
                                      return the surface pressure distribution.
  * ``airfoil_compare``             - compare multiple airfoils' geometry, and
                                      optionally their polars, side by side.
  * ``airfoil_list_database``       - list what's already available locally
                                      (NACA/UIUC/NASA/Selig/User Library) without
                                      running XFoil.

Geometry, database lookup, and generation never need XFoil. Anything that runs a
polar or Cp sweep needs a compiled XFoil binary -- see README for setup.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import List, Optional

from pydantic import BaseModel, Field
from mcp.server.fastmcp import FastMCP

mcp = FastMCP("airfoil_mcp")

# --------------------------------------------------------------------------- #
# Wire up the sibling Aerodynamics project. Its packages (geometry_generator,
# geometry_analysis, aerodynamic_analysis, airfoil_database, comparison_dashboard)
# are imported directly rather than duplicated here -- this server is a thin
# MCP layer on top of that already-tested pipeline, not a second copy of it.
# --------------------------------------------------------------------------- #
AIRFOIL_PROJECT = os.environ.get(
    "AIRFOIL_DESIGN_ANALYSIS_PATH",
    str(Path(__file__).resolve().parents[2] / "Airfoil Design & Analysis"),
)
if AIRFOIL_PROJECT not in sys.path:
    sys.path.insert(0, AIRFOIL_PROJECT)

try:
    from get_airfoil import get_airfoil, display_code
    from geometry_analysis import analyze_airfoil
    from airfoil_database import list_database as _list_database
    from aerodynamic_analysis import (
        PolarRequest,
        CpRequest,
        run_polar,
        run_cp,
        split_cp_surfaces,
        summarize_polar,
        save_polar_analysis,
        save_metrics_table,
        save_cp_distribution,
    )
    from comparison_dashboard import save_geometry_comparison
    import aerodynamic_analysis.xfoil_runner as _xfoil_runner
except ImportError as e:
    raise ImportError(
        f"Could not import the Airfoil Design & Analysis project from "
        f"'{AIRFOIL_PROJECT}'. Keep the Aerodynamics folder layout or set the "
        f"AIRFOIL_DESIGN_ANALYSIS_PATH environment variable to the "
        f"'Airfoil Design & Analysis' subfolder. Original error: {e}"
    ) from e

# Let a user-specific XFoil build override the one hardcoded in the wrapper.
_xfoil_bin_override = os.environ.get("XFOIL_BIN")
if _xfoil_bin_override:
    _xfoil_runner.XFOIL_BIN = _xfoil_bin_override

# Generated plots are separate from the airfoil database and its geometry cache.
OUTPUT_ROOT = Path(os.environ.get("AIRFOIL_MCP_OUTPUT_DIR", os.path.join(os.getcwd(), "airfoil_mcp_output")))


# --------------------------------------------------------------------------- #
# Shared helpers
# --------------------------------------------------------------------------- #
def _geometry_summary(code: str) -> dict:
    """Fetch/generate an airfoil and return its geometry report as plain values."""
    airfoil = get_airfoil(code)
    report = analyze_airfoil(airfoil)
    return {
        "code": code,
        "name": airfoil.name,
        "source": airfoil.source,
        "chord": report["chord"],
        "max_thickness": report["max_thickness"],
        "max_thickness_location": report["max_thickness_location"],
        "max_camber": report["max_camber"],
        "max_camber_location": report["max_camber_location"],
        "leading_edge_radius": report["leading_edge_radius"],
        "trailing_edge_angle": report["trailing_edge_angle"],
        "cross_sectional_area": report["cross_sectional_area"],
    }, airfoil


def _polar_metrics(polar_df) -> dict:
    m = summarize_polar(polar_df)
    return {
        "cl_max": m["cl_max"],
        "stall_angle_deg": m["stall_angle"],
        "cd_min": m["cd_min"],
        "alpha_at_cd_min_deg": m["alpha_at_cd_min"],
        "max_L_over_D": m["max_L_over_D"],
        "alpha_at_max_L_over_D_deg": m["alpha_at_max_L_over_D"],
        "best_glide_angle_deg": m["best_glide_angle"],
        "zero_lift_angle_deg": m["zero_lift_angle"],
        "lift_curve_slope_per_rad": m["lift_curve_slope"],
        "moment_coefficient_cm0": m["moment_coefficient"],
    }


def _polar_table(polar_df) -> List[dict]:
    return [
        {
            "alpha": round(row.alpha, 3),
            "CL": round(row.CL, 5),
            "CD": round(row.CD, 6),
            "CM": round(row.CM, 5),
        }
        for row in polar_df.itertuples()
    ]


def _handle_xfoil_error(e: Exception) -> str:
    """Consistent, actionable error formatting for anything that calls XFoil."""
    if isinstance(e, FileNotFoundError):
        return (
            "Error: XFoil binary not found. Set the XFOIL_BIN environment "
            "variable to your compiled XFoil binary's path, or check "
            f"aerodynamic_analysis/xfoil_runner.py's XFOIL_BIN default "
            f"(currently '{_xfoil_runner.XFOIL_BIN}')."
        )
    if isinstance(e, RuntimeError):
        return f"Error: XFoil did not converge or produce output. {e}"
    if isinstance(e, ValueError):
        return f"Error: {e}"
    return f"Error: Unexpected {type(e).__name__}: {e}"


# --------------------------------------------------------------------------- #
# Input models
# --------------------------------------------------------------------------- #
class GetGeometryInput(BaseModel):
    code: str = Field(
        ...,
        description="Airfoil code: a NACA 4- or 5-digit designation (e.g. '2412', "
        "'0012', '23012'), or a name already in the local database "
        "(e.g. 'sc20714'). Checked against the database first; if not found and "
        "it's a valid NACA code, generated analytically and cached for next time.",
        min_length=3,
        max_length=40,
    )


class RunPolarInput(BaseModel):
    code: str = Field(..., description="Airfoil code, same rules as airfoil_get_geometry.")
    reynolds: float = Field(..., description="Reynolds number, e.g. 1000000 for Re=1e6.", gt=0)
    alpha_start: float = Field(-4.0, description="Sweep start angle of attack, degrees.")
    alpha_end: float = Field(20.0, description="Sweep end angle of attack, degrees. Wide enough to see stall by default.")
    alpha_step: float = Field(1.0, description="Sweep step size, degrees.", gt=0)
    mach: float = Field(0.0, description="Freestream Mach number.", ge=0)


class GetCpInput(BaseModel):
    code: str = Field(..., description="Airfoil code, same rules as airfoil_get_geometry.")
    reynolds: float = Field(..., description="Reynolds number, e.g. 1000000 for Re=1e6.", gt=0)
    alpha: float = Field(..., description="Single angle of attack to evaluate, degrees (not a sweep).")
    mach: float = Field(0.0, description="Freestream Mach number.", ge=0)


class CompareInput(BaseModel):
    codes: List[str] = Field(..., description="Two or more airfoil codes to compare.", min_length=2, max_length=8)
    reynolds: Optional[float] = Field(
        None, description="If given, also runs and compares polars at this Reynolds number. Geometry is always compared.", gt=0
    )


class ListDatabaseInput(BaseModel):
    pass


# --------------------------------------------------------------------------- #
# Tools
# --------------------------------------------------------------------------- #
@mcp.tool(
    annotations={
        "title": "Get Airfoil Geometry",
        "readOnlyHint": True,
        "destructiveHint": False,
        "idempotentHint": True,
        "openWorldHint": False,
    }
)
def airfoil_get_geometry(params: GetGeometryInput) -> str:
    """Fetch or generate an airfoil and return its geometric properties.

    Checks the local database first (NACA/UIUC/NASA/Selig/User Library); if not
    found and the code is a valid NACA 4- or 5-digit designation, generates it
    analytically and caches it into the database for next time.

    Returns JSON with: code, name, source, chord, max_thickness (+ location),
    max_camber (+ location), leading_edge_radius, trailing_edge_angle,
    cross_sectional_area. All lengths are fractions of chord.
    """
    try:
        summary, _ = _geometry_summary(params.code)
        return json.dumps(summary, indent=2)
    except ValueError as e:
        return f"Error: {e}"
    except Exception as e:  # noqa: BLE001
        return f"Error: Unexpected {type(e).__name__}: {e}"


@mcp.tool(
    annotations={
        "title": "Run XFoil Polar Sweep",
        "readOnlyHint": True,
        "destructiveHint": False,
        "idempotentHint": True,
        "openWorldHint": False,
    }
)
def airfoil_run_polar(params: RunPolarInput) -> str:
    """Run an XFoil angle-of-attack sweep for an airfoil and return the polar plus
    performance metrics. Requires a working XFoil install (see README).

    The default sweep (-4 to 20 degrees) is wide enough to capture stall, not
    just the pre-stall linear region.

    Returns JSON with: airfoil name/source, sweep conditions, a `metrics` object
    (cl_max, stall_angle_deg, cd_min, max_L_over_D, zero_lift_angle_deg,
    lift_curve_slope_per_rad, moment_coefficient_cm0, ...), the full `polar`
    table (alpha/CL/CD/CM per point), and `plot_path`/`metrics_table_path` for
    the saved figures.

    On failure (XFoil not found, non-convergence, unrecognized code), returns
    a string starting with "Error: " explaining what went wrong.
    """
    try:
        _, airfoil = _geometry_summary(params.code)
        req = PolarRequest(
            airfoil=params.code,
            reynolds=params.reynolds,
            mach=params.mach,
            alpha_start=params.alpha_start,
            alpha_end=params.alpha_end,
            alpha_step=params.alpha_step,
        )
        polar_df = run_polar(req)
        metrics = _polar_metrics(polar_df)

        out_dir = OUTPUT_ROOT / display_code(params.code)
        prefix = f"polar_Re{params.reynolds:.0f}"
        plot_path = save_polar_analysis(polar_df, out_dir, prefix=prefix, name=airfoil.name, reynolds=params.reynolds)
        table_path = save_metrics_table(metrics_report_for_table(metrics), out_dir, prefix=f"{prefix}_metrics", name=airfoil.name)

        return json.dumps(
            {
                "airfoil": airfoil.name,
                "source": airfoil.source,
                "reynolds": params.reynolds,
                "mach": params.mach,
                "alpha_range_deg": [params.alpha_start, params.alpha_end, params.alpha_step],
                "metrics": metrics,
                "polar": _polar_table(polar_df),
                "plot_path": str(plot_path),
                "metrics_table_path": str(table_path),
            },
            indent=2,
        )
    except Exception as e:  # noqa: BLE001
        return _handle_xfoil_error(e)


@mcp.tool(
    annotations={
        "title": "Get Airfoil Cp Distribution",
        "readOnlyHint": True,
        "destructiveHint": False,
        "idempotentHint": True,
        "openWorldHint": False,
    }
)
def airfoil_get_cp_distribution(params: GetCpInput) -> str:
    """Run XFoil at a single angle of attack and return the surface pressure
    (Cp) distribution. Requires a working XFoil install (see README).

    Unlike airfoil_run_polar (a sweep across many angles), this evaluates one
    specific operating point and returns the pressure distribution over the
    airfoil surface -- useful for understanding where suction peaks, where the
    boundary layer is under the most adverse pressure gradient, etc.

    Returns JSON with: airfoil, alpha, reynolds, per-surface min Cp (and where
    it occurs), a downsampled (x, Cp) point list for each surface, and
    `plot_path` for the saved figure.

    On failure (XFoil not found, non-convergence, unrecognized code), returns
    a string starting with "Error: " explaining what went wrong.
    """
    try:
        _, airfoil = _geometry_summary(params.code)
        req = CpRequest(airfoil=params.code, reynolds=params.reynolds, alpha=params.alpha, mach=params.mach)
        cp_df = run_cp(req)
        upper, lower = split_cp_surfaces(cp_df)

        def _downsample(df, n=20):
            n = min(n, len(df))
            idx = sorted(set(int(round((len(df) - 1) * i / (n - 1))) for i in range(n)))
            return [{"x": round(float(df["x"].iloc[i]), 4), "Cp": round(float(df["Cp"].iloc[i]), 4)} for i in idx]

        out_dir = OUTPUT_ROOT / display_code(params.code)
        prefix = f"cp_alpha{params.alpha:g}"
        plot_path = save_cp_distribution(cp_df, out_dir, prefix=prefix, name=airfoil.name, alpha=params.alpha)

        return json.dumps(
            {
                "airfoil": airfoil.name,
                "alpha_deg": params.alpha,
                "reynolds": params.reynolds,
                "upper_surface": {
                    "min_cp": round(float(upper["Cp"].min()), 4),
                    "x_at_min_cp": round(float(upper["x"].iloc[upper["Cp"].idxmin()]), 4),
                    "points": _downsample(upper),
                },
                "lower_surface": {
                    "min_cp": round(float(lower["Cp"].min()), 4),
                    "x_at_min_cp": round(float(lower["x"].iloc[lower["Cp"].idxmin()]), 4),
                    "points": _downsample(lower),
                },
                "plot_path": str(plot_path),
            },
            indent=2,
        )
    except Exception as e:  # noqa: BLE001
        return _handle_xfoil_error(e)


@mcp.tool(
    annotations={
        "title": "Compare Airfoils",
        "readOnlyHint": True,
        "destructiveHint": False,
        "idempotentHint": True,
        "openWorldHint": False,
    }
)
def airfoil_compare(params: CompareInput) -> str:
    """Compare multiple airfoils' geometry side by side, and optionally their
    XFoil polars (if `reynolds` is given -- requires a working XFoil install).

    Returns JSON with a `geometry` list (one entry per airfoil, same fields as
    airfoil_get_geometry), `geometry_plot_path`, and -- if reynolds was given --
    a `polar_metrics` list (one entry per airfoil, same fields as
    airfoil_run_polar's `metrics`) plus `polar_plot_path`/`metrics_table_path`.

    On failure (XFoil not found, non-convergence, unrecognized code), returns
    a string starting with "Error: " explaining what went wrong.
    """
    try:
        geometries = []
        airfoils = []
        for code in params.codes:
            summary, airfoil = _geometry_summary(code)
            geometries.append(summary)
            airfoils.append(airfoil)

        name = "_vs_".join(display_code(c).replace(" ", "") for c in params.codes)
        out_dir = OUTPUT_ROOT / "Comparisons" / name
        geometry_plot_path = save_geometry_comparison(airfoils, out_dir)

        result = {"geometry": geometries, "geometry_plot_path": str(geometry_plot_path)}

        if params.reynolds is not None:
            polars = []
            reports = []
            for code, airfoil in zip(params.codes, airfoils):
                req = PolarRequest(airfoil=code, reynolds=params.reynolds)
                df = run_polar(req)
                polars.append((airfoil.name, df))
                metrics = _polar_metrics(df)
                reports.append({"airfoil": airfoil.name, **metrics})

            prefix = f"polar_Re{params.reynolds:.0f}"
            polar_plot_path = save_polar_analysis(polars, out_dir, prefix=prefix, name=name)
            table_path = save_metrics_table(
                [(airfoil.name, metrics_report_for_table(r)) for airfoil, r in zip(airfoils, reports)],
                out_dir,
                prefix=f"{prefix}_metrics",
                name=name,
            )
            result["polar_metrics"] = reports
            result["polar_plot_path"] = str(polar_plot_path)
            result["metrics_table_path"] = str(table_path)

        return json.dumps(result, indent=2)
    except Exception as e:  # noqa: BLE001
        return _handle_xfoil_error(e)


@mcp.tool(
    annotations={
        "title": "List Local Airfoil Database",
        "readOnlyHint": True,
        "destructiveHint": False,
        "idempotentHint": True,
        "openWorldHint": False,
    }
)
def airfoil_list_database(params: ListDatabaseInput) -> str:
    """List every airfoil already available in the local database, grouped by
    source (NACA, UIUC, NASA, Selig, User Library). Cheap and read-only --
    doesn't run XFoil or generate anything. Useful for checking what's already
    available before generating a new NACA airfoil or running analysis.

    Returns JSON: {source_name: [airfoil codes]}.
    """
    db = _list_database()
    return json.dumps({source: [f.stem for f in files] for source, files in db.items()}, indent=2)


# --------------------------------------------------------------------------- #
# Metrics-report key translation (summarize_polar's keys -> save_metrics_table's
# expected keys, which are the raw keys, not our renamed public-facing ones).
# --------------------------------------------------------------------------- #
def metrics_report_for_table(metrics: dict) -> dict:
    return {
        "cl_max": metrics["cl_max"],
        "cd_min": metrics["cd_min"],
        "alpha_at_cd_min": metrics["alpha_at_cd_min_deg"],
        "max_L_over_D": metrics["max_L_over_D"],
        "alpha_at_max_L_over_D": metrics["alpha_at_max_L_over_D_deg"],
        "best_glide_angle": metrics["best_glide_angle_deg"],
        "stall_angle": metrics["stall_angle_deg"],
        "zero_lift_angle": metrics["zero_lift_angle_deg"],
        "lift_curve_slope": metrics["lift_curve_slope_per_rad"],
        "moment_coefficient": metrics["moment_coefficient_cm0"],
    }


if __name__ == "__main__":
    mcp.run()
