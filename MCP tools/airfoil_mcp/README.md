# airfoil MCP

A standalone MCP server for airfoil geometry generation and XFoil aerodynamic
analysis. It's a thin MCP layer over
[Airfoil Design & Analysis](../../Airfoil%20Design%20%26%20Analysis/)
— point any MCP client (Claude Code, Claude Desktop) at it and ask for an
airfoil's geometry, a polar sweep, a pressure distribution, or a comparison
between airfoils.

<p align="center">
  <a href="../../Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/geometry_comparison.png"><img src="../../Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/geometry_comparison.png" width="710" alt="NACA 0012, NACA 2412 and NASA SC(2)-0714 airfoil profiles on a common chord."></a>
  <br>
  <em>The underlying airfoil library compares section geometry before a polar sweep. Geometry comparisons work without XFOIL.</em>
</p>

## Requirements

- Python: `pip install -r requirements.txt` (`mcp[cli]`, `pydantic`, `numpy`,
  `pandas`, `matplotlib`).
- The server finds the bundled `Airfoil Design & Analysis` folder relative
  to its own file. Set `AIRFOIL_DESIGN_ANALYSIS_PATH` to the absolute path
  of a different copy if needed.
- Aerodynamic calculations need a compiled `xfoil` executable on `PATH` or
  an absolute path supplied in `XFOIL_BIN`. Geometry and database lookups
  work without XFoil.

## Registering

From the `airfoil_mcp` folder, run the following command with the Claude CLI.

```bash
claude mcp add airfoil -s user -- python3 "$PWD/airfoil_server.py"
```

The server writes plots under `./airfoil_mcp_output/<airfoil>/` by default.
Use `AIRFOIL_MCP_OUTPUT_DIR` to change the output location. The geometry
generator caches new airfoils in the project's `airfoil_database/User Library/`.

## Tools

### `airfoil_get_geometry(code)`

Fetch or generate an airfoil and return its geometric properties. Checks the
local database first (NACA/UIUC/NASA/Selig/User Library); if not found and
`code` is a valid NACA 4- or 5-digit designation, generates it analytically
and caches it for next time. Never touches XFoil.

Returns JSON: `code`, `name`, `source`, `chord`, `max_thickness` (+
`max_thickness_location`), `max_camber` (+ `max_camber_location`),
`leading_edge_radius`, `trailing_edge_angle`, `cross_sectional_area`. All
lengths are fractions of chord.

### `airfoil_run_polar(code, reynolds, alpha_start=-4, alpha_end=20, alpha_step=1, mach=0)`

Run an XFoil angle-of-attack sweep and return the polar plus performance
metrics. The default range (-4° to 20°) is wide enough to capture stall, not
just the pre-stall linear region.

Returns JSON: `airfoil`, `source`, sweep conditions, a `metrics` object
(`cl_max`, `stall_angle_deg`, `cd_min`, `max_L_over_D`, `zero_lift_angle_deg`,
`lift_curve_slope_per_rad`, `moment_coefficient_cm0`, ...), the full `polar`
table (alpha/CL/CD/CM per point), and `plot_path` / `metrics_table_path` for
the saved figures.

### `airfoil_get_cp_distribution(code, reynolds, alpha, mach=0)`

Run XFoil at a single angle of attack (not a sweep) and return the surface
pressure distribution — where the suction peak is, how pressure recovers
toward the trailing edge.

Returns JSON: `airfoil`, `alpha_deg`, `reynolds`, per-surface `min_cp` (and
where it occurs), a downsampled `points` list (x, Cp) for each surface, and
`plot_path`.

### `airfoil_compare(codes, reynolds=None)`

Compare 2-8 airfoils' geometry side by side, and optionally their polars if
`reynolds` is given.

Returns JSON: `geometry` (one entry per airfoil), `geometry_plot_path`, and —
if `reynolds` was given — `polar_metrics` (one entry per airfoil),
`polar_plot_path`, `metrics_table_path`.

### `airfoil_list_database()`

List every airfoil already available locally, grouped by source (NACA, UIUC,
NASA, Selig, User Library). Cheap, read-only, never touches XFoil — useful for
checking what's already available before generating or analyzing something
new.

Returns JSON: `{source_name: [airfoil codes]}`.

## Errors

Anything that fails (unrecognized airfoil code, XFoil not found, XFoil
non-convergence) returns a string starting with `"Error: "` explaining what
went wrong and, where relevant, how to fix it — never a raw exception.

## Example

> "Compare NACA 0012 and NACA 2412 at Re=1e6 — which has the better L/D, and
> where does each one stall?"

The model calls `airfoil_compare` with `codes=["0012", "2412"]`,
`reynolds=1000000`, and can read stall angle and max L/D straight off the
returned `polar_metrics`.
