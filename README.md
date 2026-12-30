# Aerodynamics

These studies connect potential flow and lifting-line theory with airfoil design, boundary layers and wing performance. The notebooks work through the equations. The Python studies compare design choices and keep the figures alongside the calculations.

## Project directory

| Folder | Focus | Report or results |
| --- | --- | --- |
| [Formation Flight](Formation%20Flight/) | Wake interaction, roll trim and drag | [Flight report](Formation%20Flight/Report/Formation%20Flight%20Report.pdf) |
| [Thin Airfoil Theory](Thin%20Airfoil%20Theory/) | Panel verification, wind-tunnel data, loads and flutter | [Seven studies](Thin%20Airfoil%20Theory/README.md) |
| [Airfoil Design & Analysis](Airfoil%20Design%20%26%20Analysis/) | Geometry and XFOIL polars | [Polar comparison](Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/polar_Re1000000.png) |
| [UAV airfoil selection](UAV%20airfoil%20selection/) | Cruise efficiency and low-speed performance | [Selection report](UAV%20airfoil%20selection/results/milestone4_final_selection_report.md) |
| [Boundary layer transition](Boundary%20layer%20transition/) | Laminar separation and drag sensitivity | [Results](Boundary%20layer%20transition/RESULTS.md) |
| [Delta wing vortex lift](Delta%20wing%20vortex%20lift/) | Attached flow and vortex lift | [Results](Delta%20wing%20vortex%20lift/RESULTS.md) |
| [Flow around Cylinder](Flow%20around%20Cylinder/) | Circulation and lift in potential flow | [Notebook](Flow%20around%20Cylinder/Flow%20around%20Cylinder.ipynb) |
| [MCP tools](MCP%20tools/) | Airfoil analysis and LaTeX reports | [Tool guide](MCP%20tools/README.md) |

## Studies

### Formation flight

At equal lift, the leader’s wake produces an uneven load on the trailing wing. Cancelling the rolling moment adds 604.55 N of drag. The model still gives **31.30% lower total drag** for the trailer at this position, assuming equal parasite drag. The required **+49.42°** aileron deflection extrapolates a linear control law. The calculation does not establish whether an A320 can achieve this trim.

<p align="center">
  <a href="Formation%20Flight/Figures/extracted/trailer_span_loading_trim_vs_untrim.png"><img src="Formation%20Flight/Figures/extracted/trailer_span_loading_trim_vs_untrim.png" width="680" alt="Span loading on the trailing wing before and after aileron trim."></a>
  <br>
  <em>Roll trim moves lift away from the strongest upwash. The span loading remains asymmetric.</em>
</p>

[Notebook](Formation%20Flight/Formation%20Flight.ipynb) · [Report](Formation%20Flight/Report/Formation%20Flight%20Report.pdf) · [Leader and trailer](Formation%20Flight/Figures/extracted/leader_vs_trailer_span_loading.png)

### Thin airfoil theory

On a NACA 2412 at 5°, refining the mesh changed lift by **0.08%**. The original trailing-edge pressure estimate fell from −2.24 to −182.78. I checked the panel method against the exact Joukowski solution and published wind-tunnel data, then compared loads at equal lift. A separate pitch and plunge model shows when flutter or static divergence occurs first.

<p align="center">
  <a href="Thin%20Airfoil%20Theory/results/trailing_edge.png"><img src="Thin%20Airfoil%20Theory/results/trailing_edge.png" width="820" alt="NACA 2412 lift and surface pressure under mesh refinement with three trailing-edge treatments."></a>
  <br>
  <em>The pressure at the nearest panel depends on how the gap is modelled. The right plot compares pressure at a fixed station.</em>
</p>

[Seven studies](Thin%20Airfoil%20Theory/README.md) · [Wind-tunnel comparison](Thin%20Airfoil%20Theory/VALIDATION.md) · [Flutter and divergence](Thin%20Airfoil%20Theory/FLUTTER.md) · [Notebook](Thin%20Airfoil%20Theory/Thin%20Airfoil%20Theory.ipynb)

### Airfoil geometry and performance

The Python workflow generates or imports a section, measures its geometry and passes the same coordinates to XFOIL. The comparison uses NACA 0012, NACA 2412 and NASA SC(2)-0714 at a Reynolds number of one million.

<p align="center">
  <a href="Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/polar_Re1000000.png"><img src="Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/polar_Re1000000.png" width="680" alt="XFOIL predictions for three airfoil sections at the same Reynolds number."></a>
  <br>
  <em>A common Reynolds number makes it easier to compare the three sections.</em>
</p>

[Geometry](Airfoil%20Design%20%26%20Analysis/Comparisons/NACA0012_vs_NACA2412_vs_SC20714/geometry_comparison.png) · [Comparison script](Airfoil%20Design%20%26%20Analysis/compare_airfoils.py) · [XFOIL wrapper](Airfoil%20Design%20%26%20Analysis/aerodynamic_analysis/)

### Airfoil choice for a small aircraft

SD7037 gave the best cruise performance in this four-section comparison. Its estimated wing-only lift-to-drag ratio was **26.6**. The choice depends on accepting a higher low-speed operating point because the original target fell just below the estimated stall speed.

<p align="center">
  <a href="UAV%20airfoil%20selection/results/figures/m4_sd7037_vs_s1223_trade.png"><img src="UAV%20airfoil%20selection/results/figures/m4_sd7037_vs_s1223_trade.png" width="680" alt="Cruise and low-speed performance of SD7037 and S1223."></a>
  <br>
  <em>The section with the strongest low-speed performance carries a drag penalty at cruise.</em>
</p>

[Data](UAV%20airfoil%20selection/data/processed/) · [Scorecard](UAV%20airfoil%20selection/results/milestone3_corrected_report.md) · [Finite-wing analysis](UAV%20airfoil%20selection/scripts/run_milestone4_final_selection.py)

### Boundary layer transition

For an illustrative sailplane section, the model predicts laminar separation at **43.1% of the chord**. Disturbance growth remains below every transition threshold tested before that point. The imposed velocity profile is synthetic.

<p align="center">
  <a href="Boundary%20layer%20transition/figures/n_factor_growth.png"><img src="Boundary%20layer%20transition/figures/n_factor_growth.png" width="680" alt="Disturbance amplification along the model sailplane section."></a>
  <br>
  <em>The calculated amplification reaches 3.84 at separation, below the lowest threshold of 9.</em>
</p>

[Assumptions](Boundary%20layer%20transition/DESIGN.md) · [Sensitivity plots](Boundary%20layer%20transition/figures/) · [Verification](Boundary%20layer%20transition/VERIFICATION.md)

### Vortex lift on a delta wing

A reduced-order model separates attached-flow lift from the contribution of leading-edge vortices on a 65° delta wing. The vortex share of total modelled lift rises from **16.4% to 26.6%** as incidence increases from 10° to 20° in the baseline case.

<p align="center">
  <a href="Delta%20wing%20vortex%20lift/figures/vortex_lift_decomposition.png"><img src="Delta%20wing%20vortex%20lift/figures/vortex_lift_decomposition.png" width="680" alt="Attached-flow and vortex contributions to lift as incidence changes."></a>
  <br>
  <em>The vortex contribution grows faster than the attached-flow contribution over this range.</em>
</p>

[Model](Delta%20wing%20vortex%20lift/DESIGN.md) · [Breakdown sensitivity](Delta%20wing%20vortex%20lift/figures/lift_with_breakdown.png) · [Checks](Delta%20wing%20vortex%20lift/VERIFICATION.md)

### Potential flow around a cylinder

Adding circulation moves the stagnation points and produces lift. The integrated drag coefficient stays below 10⁻¹⁰ in magnitude, illustrating why an inviscid model cannot explain wake drag.

[Force integration](Flow%20around%20Cylinder/Flow%20around%20Cylinder.ipynb) · [Analytical checks](Flow%20around%20Cylinder/README.md)

### Analysis and reporting tools

Two Model Context Protocol servers expose the airfoil workflow and report generation. The airfoil server calls XFOIL through the Python analysis code. The report server compiles equations, figures and tables into a PDF.

[Airfoil tools](MCP%20tools/airfoil_mcp/README.md) · [Report tools](MCP%20tools/latex_report_mcp/README.md)

## Running the studies

Open each notebook from its own folder. The [airfoil pipeline](Airfoil%20Design%20%26%20Analysis/README.md) uses `python get_airfoil.py 2412 1000000` for the NACA 2412 example. The aerodynamic calculations require XFOIL. The [UAV study](UAV%20airfoil%20selection/README.md) can repeat the selection from saved polars. The [transition](Boundary%20layer%20transition/README.md) and [delta wing](Delta%20wing%20vortex%20lift/README.md) folders have separate environments and tests.

Each project keeps its own test instructions. Workflow files inside study folders document the original checks. GitHub Actions does not run them from those nested folders.
