# Thin airfoil theory, surface loads and flutter

At 5° on a NACA 2412, I refined the mesh from 80 to 640 panels. The lift coefficient changed by **0.08%**. The original estimate of the pressure coefficient at the open trailing edge fell from **−2.24 to −182.78**. Which results could I trust once lift appeared to have converged?

![Lift, pressure at the nearest upper panel and pressure at a fixed station as the mesh is refined](results/trailing_edge.png)

The middle plot shows the pressure coefficient from the exterior velocity at the nearest panel midpoint, which shifts as the mesh is refined. At 640 panels, this value is −21.93 (open gap) and +0.51 (sheet across the same gap). The right plot tracks a fixed station at 98% chord. The [mesh study](TRAILING_EDGE.md) separates both checks from the original endpoint estimate.

[Notebook](Thin%20Airfoil%20Theory.ipynb) · [Solver](airfoil_panel/) · [Results](results/) · [Reproduce the results](#reproduce-the-results)

## Seven studies

| Study | What I checked | Result |
| --- | --- | --- |
| 1. [Trailing edge](TRAILING_EDGE.md) | Open gap, gap sheet and a separate sharp section | With the gap sheet, doubling the mesh from 640 to 1,280 panels changed the pressure coefficient at 98% chord by less than 0.0001. |
| 2. [Joukowski benchmark](VERIFICATION.md) | Lift and pressure against an exact solution | At 1,280 panels equally spaced in circle angle, the absolute error in the lift coefficient from circulation was 0.00000145. Near the cusp, the largest absolute pressure coefficient error was 4.25. |
| 3. [Model agreement](VALIDITY.md) | 516 NACA sections, 24 angles and two trailing edges | 4,690 of 12,384 sharp-edge cases met both limits (0.05 in lift coefficient and 0.01 in quarter-chord moment coefficient), allowing for mesh refinement. |
| 4. [Wind-tunnel measurements](VALIDATION.md) | 78 load readings and 181 matched pressures | At 16.4° on the tripped NACA 2412, the lift coefficient was 2.21 (panel solver) and about 1.26 (digitised measurement). |
| 5. [Spar and hinge loads](LOADS.md) | Torque about 30% chord at equal lift of 900 N/m | Torque reversed from +51.9 N·m/m (NACA 0012) to −66.5 N·m/m (NACA 2412). |
| 6. [Unsteady loads](UNSTEADY.md) | Prescribed pitch and plunge of a flat plate at reduced frequency 0.20 | Changing plunge from a 90° lead to a 90° lag shifted the work done by the air from +21.4 to −49.8 J/m per cycle. |
| 7. [Flutter and divergence](FLUTTER.md) | A section free to pitch and plunge | Moving the elastic axis from 35% to 42% chord shifted the first instability from flutter at 73.88 m/s to static divergence at 79.71 m/s. |

## Which instability comes first?

![Flutter and divergence speeds as the elastic axis, mass, stiffness and damping vary](results/flutter/design.png)

Moving the elastic axis aft raised the oscillatory crossing to 84.75 m/s at 42% chord. Static divergence occurred first at 79.71 m/s. I used the lower of the two speeds in the [design map](results/flutter/envelope.csv).

The steady solver assumes two-dimensional, incompressible, inviscid flow, and its pressure drag is a numerical residual. The wind-tunnel comparison shows where the steady predictions depart from measurements. The [wake model](airfoil_panel/unsteady.py) and [stability model](airfoil_panel/flutter.py) assume small motions in attached flow. The assumed springs, mass and damping describe an illustrative section, and the calculated speeds do not establish aircraft flight limits.

## Reproduce the results

Use Python 3.11 or later. From the repository root on macOS or Linux, run these commands.

~~~sh
cd "Thin Airfoil Theory"
python3 -m venv .venv
source .venv/bin/activate
python -m pip install '.[study,test]'
python -m pytest -q
python -m examples.reproduce
~~~

The [reproduction script](examples/reproduce.py) rebuilds all seven studies in a temporary directory. It verifies that all 71 output files are present and non-empty, then compares selected columns across 25,084 rows in seven [saved tables](results/). Labels must match exactly, and numeric values use relative and absolute tolerances of 1e−6 and 1e−8. Timings and image pixels can vary between machines.

The [Joukowski checks](VERIFICATION.md#roundoff-near-the-cusp) also reconstruct pressure errors from all 10,080 panel records in each run, including the points nearest the cusp.

Open the [notebook](Thin%20Airfoil%20Theory.ipynb) with `jupyter notebook "Thin Airfoil Theory.ipynb"` to work through the first study. Each report includes the command to regenerate its tables and figures in place. The [wind-tunnel inputs](data/wind_tunnel/) and [XFOIL reference](data/xfoil/reference.csv) are included. XFOIL 6.99 is required only when regenerating the reference.
