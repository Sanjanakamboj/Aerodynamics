# Thin airfoil theory and the NACA 2412 trailing edge

At 5° incidence on the generated NACA 2412, increasing the panel count from 80 to 640 changed the lift coefficient by **0.08%** (0.863412 to 0.864106). Over the same range, the original estimate of the trailing-edge pressure coefficient fell from **−2.24 to −182.78**. Checking lift alone missed the pressure spike.

![Mesh refinement at 5°](results/trailing_edge.png)

## What changed

The original calculation left the 0.00252-chord gap open and used the nodal vortex strength as the surface speed. The endpoint estimate $1-\gamma_0^2$ is retained as a diagnostic for unit freestream speed. At 640 panels, reconstructing the exterior velocity alone still gave a pressure coefficient of −21.9323 at the upper surface panel midpoint nearest the trailing edge. With a source and vortex sheet across the same gap, the value at that midpoint was **0.5072**. All panel midpoints are included. The sharp edge uses a different thickness distribution. The two finite-gap cases use identical coordinates.

The nearest midpoint moves as the mesh is refined. At a fixed upper surface station (x/c = 0.98), the gap model gave 0.15041 (640 panels) and 0.15034 (1,280 panels). The middle plot uses a symmetric log scale, linear between −1 and 1.

## Loads at 5°

| NACA 2412 input | Total panels | Zero-lift angle from thin airfoil theory | Thin airfoil lift | Circulation lift | Pressure lift |
|---|---:|---:|---:|---:|---:|
| Geometry.xlsx | 34 | −2.0638° | 0.77463 | 0.85248 | 0.83174 |
| Generated with a gap | 640 | −2.0772° | 0.77611 | 0.86420 | 0.86233 |

Both panel calculations use the gap sheet. The workbook contains 35 points. Interpolate the upper and lower surfaces separately onto 18 equally spaced chord stations, then average the two ordinates at each station. For the generated section, use the known NACA mean line because thickness is applied normal to it. The two profiles differ in both geometry and discretisation.

![Pressure on both surfaces](pressure.png)

## Model limits

The [panel model](airfoil_panel/panel.py) assumes steady, inviscid, incompressible flow in two dimensions. The sheet across the gap permits flow. At 640 panels, the dimensionless source flux was 0.001869. The surface pressure integral covers both faces and excludes base pressure, and the pressure drag coefficient is a residual. These checks establish numerical behaviour only. The calculation does not resolve pressure at the exact corner. Do not use it to predict stall, separation or viscous drag.

## Reproduce the results

After [installation](README.md#reproduce-the-results), run `python -m examples.te_diagnostic` to regenerate the two plots and [15 mesh cases](results/trailing_edge.csv). The [notebook](Thin%20Airfoil%20Theory.ipynb) compares the workbook with generated profiles. Run `python -m examples.benchmark` to time 21 angles with and without matrix reuse.
