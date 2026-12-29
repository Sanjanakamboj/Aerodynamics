# Airfoil Design & Analysis

A Python pipeline for generating airfoil geometry, analyzing it (both
geometrically and aerodynamically via XFOIL), and comparing multiple
airfoils side by side.

<p align="center">
  <a href="Comparisons/NACA0012_vs_NACA2412_vs_SC20714/polar_Re1000000.png"><img src="Comparisons/NACA0012_vs_NACA2412_vs_SC20714/polar_Re1000000.png" width="710" alt="XFOIL polars for NACA 0012, NACA 2412 and NASA SC(2)-0714."></a>
  <br>
  <em>All three sections use the same Reynolds number of one million. Compare drag at the same lift coefficient to see the cost of producing lift.</em>
</p>

## Overview

`get_airfoil("2412")` is the core entry point. It checks the local
airfoil database first, and only falls back to generating a NACA
4/5-digit airfoil analytically if the code isn't found there. Either
way, every airfoil comes back as the same `Airfoil` object, so nothing
downstream needs to know whether the geometry was generated or looked
up.

Run everything at once:

```bash
python get_airfoil.py 2412 1000000
```

This fetches/generates NACA 2412, runs geometry analysis, runs an XFOIL
polar sweep at Re=1,000,000, sanity-checks the wrapper against a second
Reynolds number, and computes a Cp distribution at the best-L/D angle --
saving everything into `Airfoils/NACA 2412/`.

## Optimize an airfoil at fixed lift

Find the lowest-drag section at fixed lift. Default runs compare against NACA 2412 at Re = 200,000, Mach 0.044 and Cl = 0.49, requiring |Cm| ≤ 0.10 and nominal thickness between 12% and 14% of chord.

Open [Actions → Airfoil Optimization](https://github.com/Sanjanakamboj/Aerodynamics/actions/workflows/airfoil-optimization.yml) → **Run workflow** on `main`. Enter thickness inputs as chord fractions, set `mode` to `grid`, `de` or `both`, and download `airfoil-optimization-results`.

- `grid` tests 51 NACA four-digit sections by default across each whole percentage thickness in the interval, using 1–4% camber at 20%, 30%, 40% or 50% chord and one symmetric section per thickness.
- `de` runs differential evolution on continuous NACA parameters (0–6% camber, 20–60% chord position, chosen thickness range) with a default seed of 42 and a default limit of six generations.
- `both` seeds the continuous search with the best feasible `grid` section when available.

The sweep runs from −4° to 9° and evaluates drag at target lift on the rising branch, interpolating only across adjacent converged points. Compare the initial sweep (160 panels, 0.5° steps) and the finalist checks (200 panels, 0.25° steps) in `summary.md`. Use `comparison.pdf` to compare the sections and their drag polars. Check `history.csv` for rejections and `best.dat` for the lowest-drag verified shape. The job fails if no candidate is verified. Treat results as 2D XFOIL estimates. Reaching the generation limit does not establish convergence.

Run locally in this folder with Python 3.12, a new or empty output directory, and XFOIL on `PATH` or `XFOIL_BIN` set to the absolute executable path.

```bash
python -m pip install -r requirements-optimization.txt
python -m pytest -q tests
python optimize_airfoil.py --mode both --output-dir optimization_results
```

## Structure

- **`get_airfoil.py`** -- main entry point (see above)
- **`geometry_generator/`** -- NACA 4- and 5-digit generation, and
  `.dat` coordinate file import (Selig/Lednicer format auto-detected)
  - `naca4.py`, `naca5.py`, `camber.py`, `thickness.py`, `spacing.py` --
    the generators and their shared building blocks
  - `airfoil.py` -- the canonical `Airfoil` type every code path returns
  - `import_dat.py`, `utils.py`
- **`airfoil_database/`** -- local database of `.dat` files, searched
  before falling back to generation
  - `NACA/`, `UIUC/`, `Selig/` -- currently empty, ready to populate
  - `NASA/` -- seeded with SC(2)-0714
  - `User Library/` -- airfoils you generate get auto-saved here, so
    the next lookup finds them instead of regenerating
- **`geometry_analysis/`** -- geometric metrics (max thickness/camber +
  location, leading-edge radius, trailing-edge angle, cross-sectional
  area, curvature) and the shape/thickness/curvature plots
- **`aerodynamic_analysis/`** -- the XFOIL wrapper and everything built
  on it
  - `xfoil_runner.py` -- `PolarRequest`/`run_polar()` for an alpha
    sweep, `CpRequest`/`run_cp()` for a single-alpha pressure
    distribution. Geometry is always resolved through `get_airfoil()`
    first, so XFOIL analyzes the exact same shape shown in the geometry
    plots -- never XFOIL's own internal NACA generator.
  - `polar_analysis.py` -- performance metrics from a polar: CLmax,
    CDmin, max L/D, best glide angle, stall angle, zero-lift angle,
    lift-curve slope, moment coefficient (CM0)
  - `plots.py` -- lift curve + drag polar, Cp distribution, and a
    metrics table. All three accept either one airfoil or several
    overlaid (used for comparisons and Reynolds-number validation)
  - `validate.py` -- sanity-checks the wrapper for a given airfoil
    across two Reynolds numbers (symmetric-airfoil CL check, higher-Re
    lower-drag check)
- **`comparison_dashboard/`** -- overlay multiple airfoils' geometry
- **`compare_airfoils.py`** -- comparison entry point
- **`Airfoils/<code>/`** -- generated output per airfoil (geometry
  plots, polar `.dat` + plots + metrics table, Cp plot)
- **`Comparisons/<names>/`** -- generated output per comparison

## Usage

Geometry only:

```bash
python get_airfoil.py 2412
```

Also run aerodynamic analysis at a given Reynolds number (angle of
attack for the Cp plot is optional -- defaults to the best-L/D angle
from the polar just computed):

```bash
python get_airfoil.py 2412 1000000
python get_airfoil.py 2412 1000000 6      # Cp distribution at alpha=6 deg instead
```

Compare multiple airfoils (geometry, and polars/metrics if `--re` is given):

```bash
python compare_airfoils.py 0012 2412 sc20714 --re 1000000
```

Sanity-check the XFOIL wrapper on any airfoil:

```bash
python aerodynamic_analysis/validate.py 0012
```

## Requirements

- Python 3, numpy, pandas, matplotlib
- For aerodynamic analysis, install a compiled `xfoil` executable on
  `PATH` or set `XFOIL_BIN` to its absolute path. Geometry and database
  operations work without XFOIL.

## Notes

- Folder/file names are snake_case throughout (`geometry_generator`,
  not `Geometry Generator`) specifically so everything is importable as
  normal Python packages -- a space in the path breaks `import`.
- `NACA`, `UIUC`, and `Selig` database folders are empty placeholders
  today; only `NASA/` and whatever you've generated into
  `User Library/` are populated.
