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

Open [Actions → Airfoil Optimization](https://github.com/Sanjanakamboj/Aerodynamics/actions/workflows/airfoil-optimization.yml) → **Run workflow** on `main`. Enter thickness inputs as chord fractions, select a search mode and download `airfoil-optimization-results`. See [Phase 3](#phase-3-refine-de-216-with-cst) for `cst`, [Phase 4](#phase-4-compare-multipoint-cst-designs-with-cst-638) for `multipoint`, [Phase 5](#phase-5-optimize-across-reynolds-numbers-and-lift-coefficients) for `robust` and [Phase 6](#phase-6-refine-rc-596-and-check-intermediate-conditions) for `refine`.

### NACA search modes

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

### Phase 3. Refine DE 216 with CST

To repeat the search in Airfoil Optimization, select `cst`, enter `DE216` for `baseline` and set `de_maxiter` to 25. The original DE 216 coordinates from [run 52540455321](https://github.com/Sanjanakamboj/Aerodynamics/actions/runs/52540455321) are the reference, and the degree-five class–shape transformation (CST) fit provides the starting shape. Differential evolution varies maximum vertical thickness and ten thickness and camber coefficients while retaining the fitted trailing-edge gap.

XFOIL screens at the target lift with 160 panels. The reference and finalists are then checked at 200 panels (0.25° steps) and 240 panels (0.1° steps). Finalists must satisfy the moment limit on both sweeps and are ranked by the higher drag coefficient of the two. Use `summary.json` for the coefficients, `best_cst.dat` for the best verified CST section and `best.dat` for the overall selection, which can retain DE 216.

```bash
python optimize_airfoil.py --mode cst --baseline DE216 --de-maxiter 25 --output-dir cst_results
```

### Phase 4. Compare multipoint CST designs with CST 638

In Airfoil Optimization, select `multipoint` and enter `CST638` for `baseline`. The optimizer starts from the [saved CST 638 coefficients](https://github.com/Sanjanakamboj/Aerodynamics/actions/runs/52543704255). Set `target_cl` from 0.15 to 1.40 for the center and use `de_maxiter` up to 60. With `target_cl` set to 0.49, the five lift coefficients are 0.39, 0.44, 0.49, 0.54 and 0.59.

XFOIL screens each shape at all five lift coefficients using 160 panels. Finalists must meet the pitching moment limit at each lift on both the 200-panel and 240-panel sweeps. At each lift, the candidate drag coefficient is divided by the CST 638 drag coefficient on the same sweep and the larger ratio is kept. The score is the average of the mean and the maximum of those five ratios. A score below 1 improves the combined result. Check both sweeps in `points.csv` for any increase at individual lifts and find the selected coordinates in `best.dat`.

To compare seeds, repeat the command with `--seed 137` and a new output directory.

```bash
python optimize_airfoil.py --mode multipoint --baseline CST638 --de-maxiter 40 --seed 42 --output-dir multipoint_results
```

### Phase 5. Optimize across Reynolds numbers and lift coefficients

Select `robust` in Airfoil Optimization with `baseline` set to `MP1227` to start from the [original MP 1227 coefficients](https://github.com/Sanjanakamboj/Aerodynamics/actions/runs/52547478813). The default Reynolds number of 200,000 gives 150,000, 200,000 and 250,000 (75%, 100% and 125% of the input, rounded to integers). The optimizer keeps Mach fixed and uses the same five lift targets as Phase 4 at each Reynolds number.

The 200-panel and 240-panel verification sweeps must each return all 15 results within the pitching moment limit. As in Phase 4, take the larger drag ratio between the two sweeps at each condition, then average the mean and the maximum of these 15 ratios. Check `points.csv` for individual losses even when the score improves. If MP 1227 is retained, compare it with the best verified challenger in `challenger_points.csv`. Find the selected coordinates in `best.dat`.

```bash
python optimize_airfoil.py --mode robust --baseline MP1227 --de-maxiter 40 --seed 137 --output-dir robust_results
```

### Phase 6. Refine RC 596 and check intermediate conditions

Select `refine` in Airfoil Optimization and set `baseline` to `RC596`. The optimizer starts with the [saved coefficients](optimization/refine.py) from the local Phase 5 run with seed 137. It varies the nose camber coefficient by ±0.04 alongside the eleven existing CST variables, keeps the 15 conditions and scoring method from Phase 5, and verifies up to 12 finalists using the 200-panel and 240-panel sweeps.

After selection, the workflow compares RC 596 with the best verified challenger using direct lift solves at 240 panels. It adds the midpoints between Reynolds numbers and between lift targets, then checks the 30 new combinations. These checks do not affect the ranking. Find wins, ties, losses and missing pairs in `holdout.csv`. Check `best.dat` for the selected coordinates. Even if RC 596 is retained, check `best_cst.dat` for the challenger.

```bash
python optimize_airfoil.py --mode refine --baseline RC596 --de-maxiter 40 --seed 137 --output-dir refine_results
```

## Validate RC 596 with CFD

Compare the drag predicted by XFOIL and SU2 for RC 596 at the same lift coefficient. Open Actions, select `RC 596 CFD validation` and click `Run workflow`. The workflow keeps the [saved RC 596 geometry](optimization/refine.py) fixed at Reynolds numbers of 150,000, 200,000 and 250,000 and Cl values of 0.39, 0.44, 0.49, 0.54 and 0.59.

XFOIL solves directly for each Cl at Mach 0.044 with 240 panels and Ncrit 9. SU2 8.6.0 solves the steady, incompressible 2D RANS equations across a series of angles of attack using the fully turbulent SST model, 0.1% freestream turbulence and a turbulent to molecular viscosity ratio of 10. We also run SST with Langtry–Menter transition at all three Reynolds numbers on the standard mesh. At Re 200,000, we repeat the fully turbulent SST sweep on a finer Gmsh mesh. The two meshes check sensitivity to resolution but cannot establish grid convergence.

The transition assumptions differ between solvers. The workflow compares predictions and does not establish experimental accuracy.

Download `rc596-cfd-results` and open `comparison.png` or `summary.md`. In `matched.csv`, differences in drag, angle of attack and quarter-chord pitching moment are SU2 minus XFOIL, and drag percentages are relative to XFOIL. We use exact hits or interpolate on a single rising segment between adjacent converged angles. We never extrapolate or interpolate across a failed case. Check `polars.csv` for convergence, wall y+ and missing points. The archive also includes the meshes, solver settings, histories and surface data.

## Phase 8. Rank CST designs with XFOIL and CFD

Open `Multi-fidelity airfoil optimization` in Actions and click `Run workflow`. By default, the workflow runs seven generations for each of four differential evolution searches (seeds 42, 137, 271 and 811).

- Each search starts with 32 shapes, varies the same 12 CST parameters as Phase 6 and uses the same 15 combinations of Reynolds number and Cl as Phase 7. The search checks 12–14% thickness and `|Cm| ≤ 0.1`.
- Screening uses 160-panel XFOIL at Mach 0.044, followed by independent 240-panel solves on up to 12 distinct shapes.
- The workflow keeps the two lowest-scoring shapes that meet the separation limits. The RMS difference in surface ordinates must be at least 0.00050 chord from RC 596 and 0.00075 chord between finalists. MF1 and MF2 identify the finalists within a run. Check `shortlist.csv` for their seeds and parameters.
- SU2 evaluates RC 596, MF1 and MF2 using SST with Langtry–Menter transition from 0.5° to 4° in steps of 0.5° and compares Cd at matched Cl using adjacent converged angles.
- Each score averages the mean and the worst ratio of candidate Cd to RC 596 Cd across the 15 conditions. Scoring is repeated with a finer mesh at Re 200,000 and separately with fewer angles.

The lowest-scoring eligible design on the standard mesh wins only if all three CFD scores are below 1. Otherwise, RC 596 is kept. A better score can include higher drag at individual conditions. These numerical checks cannot establish experimental accuracy.

Download `multifidelity-results` and open `comparison.png`, `ranking.csv` and `matched.csv` to compare where each design gained or lost drag. The selected section is saved in `best.dat` and `best_cst.json`.

## Phase 9. View the unsteady wake of RC 596

Open `RC 596 unsteady wake` in GitHub Actions and click `Run workflow`. Compare RC 596 at angles of attack of 4°, 8°, 12°, 16° and 20° with Re fixed at 200,000.

For each angle, SU2 runs 2D fully turbulent SST URANS for 2,400 physical steps at `Δt* = 0.02`, where `t* = tU∞/c`. The workflow discards the first 1,200 steps for startup and saves every second step of the remaining 1,200 for 600 frames per movie.

Download `rc596-unsteady` and open `comparison.mp4` to see all five angles together. Open the individual movies from `a4/wake.mp4` through `a20/wake.mp4` to see the force histories. The air moves to the right. Warm colors show counterclockwise rotation and cool colors show clockwise rotation on the same signed spanwise vorticity scale. Markers track lift and drag at the displayed time.

Use `comparison.csv` and `summary.md` to check the mean lift and drag coefficients and the dominant chord-based Strouhal number `St = fc/U∞`. We report a frequency only if residual checks pass and lift and both wake probes show the same persistent peak within one FFT bin. The probes measure transverse velocity 0.25 and 0.60 chords downstream from the trailing edge. A missing peak leaves weak or irregular shedding unresolved. The calculation cannot establish three-dimensional stall behavior or experimental accuracy.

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
