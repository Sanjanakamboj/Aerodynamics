# 6. Project Milestones

| # | Milestone | Scope | Status |
|---|---|---|---|
| 0 | Mission definition & repo scaffold | Mission, operating envelope, candidate set, methodology, criteria, verification plan (docs 01–05); modular repo structure | **Done** (this session) |
| 1 | Analysis pipeline + verification | XFOIL wrapper (geometry loading, polar sweep runner, robust parsing), run on E387 reference case only, full verification per Section 5 (convergence, panel sensitivity, literature sanity checks, physical sanity checks) | **Done** (this session) |
| 2 | Full candidate dataset | Run all 4 candidates × 6 Reynolds numbers × full α sweep through the *verified* pipeline; store raw + processed polar data with convergence metadata | **Done** |
| 3 | Comparison metrics & visualization | Compute the 8 criteria from Section 4 for every candidate; scorecard, robustness analysis, weighting-sensitivity study, comparison figures | **Done** |
| 4 | Trade study & selection | Explicit weighting decision, resolve the stall-margin finding, mission-weighted selection with written rationale (no airfoil selected before this point) | **Done** |
| 5 (stretch) | 2D→3D bridge | Lifting-line or vortex-lattice wing model using the selected airfoil's 2-D polar, to report actual aircraft-level C_L, C_D, L/D, and stall behavior (not just sectional coefficients) | Planned / stretch |

Milestone 2 additionally found and corrected a real analysis-method limitation (S1223
sequential-sweep convergence collapse, traced to boundary-layer warm-start
contamination and fixed with a validated, opt-in `independent_points` method) and a
single-point solver artifact — both documented in
[results/milestone2_dataset_report.md](../results/milestone2_dataset_report.md).

Milestone 3 did not select a winner: sd7037 ranked first under all three weighting
philosophies tested, but not by a decisive margin (narrowing to a 0.02-point gap over
s1223 under safety-focused weighting), and the lower rankings were not stable across
schemes — see [results/milestone3_scorecard_report.md](../results/milestone3_scorecard_report.md).

**Milestone 3 correction — aerodynamic validity mask.** Before proceeding to Milestone
4, every M2 polar point was classified into attached/pre-stall, near-stall, or
post-stall confidence bands (derived from each polar's own shape: lift-curve departure
from linearity, the CLmax rollover point, and premature non-monotonicity — not manual
point deletion). Findings: no headline number changed, but CLmax (for all four
candidates, at every Reynolds number) is structurally near-stall-band data — XFOIL's
best estimate, not a verified quantity — while every metric that actually drove the M3
ranking (cruise drag, cruise L/D, cruise pitching moment) was confirmed to already sit
in the attached-flow region for all four candidates. The scorecard's normalization was
also revised from candidate-relative min-max (which stretched small real differences to
look as significant as large ones) to requirement-anchored (CLmax vs. the mission's 1.37
c_l) and ratio-based scaling. Net effect: sd7037 leads more decisively than the original
M3 scorecard suggested, and the near-tie with s1223 seen under some weightings does not
survive the correction — see
[results/milestone3_corrected_report.md](../results/milestone3_corrected_report.md) for
the full audit.

**Milestone 4 — TECHNICAL PROJECT COMPLETE.** Built a finite-wing (Prandtl lifting-line)
correction on top of the corrected M3 dataset: recomputed the mission's low-speed
$C_L$≈1.37 requirement from first principles (confirmed correctly an aircraft-level
quantity), separated it explicitly from 2-D section $c_l$, and derived an estimated
**finite-wing cruise L/D** (wing-only: profile + induced drag, explicitly excluding
fuselage/tail/gear/interference/trim drag), induced drag, and a preliminary stall-speed
**estimate** (2-D near-stall $c_l$ used as an explicit proxy for finite-wing $C_{L,max}$,
never presented as validated) for all four candidates.
**Selected: SD7037, conditional on the mission accepting a higher margined approach
speed. Runner-up: S1223** (the more serious alternative, not a fallback, if a low
approach speed becomes a hard, non-negotiable mission constraint).

Two correction passes followed the initial draft:
1. **Terminology correction**: re-verified the full numerical chain independently (12
   new unit tests in `tests/test_finite_wing.py`, all passing — no computed value
   changed), corrected "aircraft-level" wording that overstated what a wing-only
   estimate represents, and redesigned the SD7037-vs-S1223 trade figure into a
   single-direction diverging bar chart.
2. **Mission-interpretation correction**: an independent review caught that the first
   draft treated a small (~5.6%) increase in the assumed loiter/approach speed
   (9.0→9.5 m/s) as "resolving" sd7037's stall-margin shortfall — but 9.5 m/s only
   reaches sd7037's *bare, zero-margin* proxy stall point (≈9.12 m/s), not a speed
   with any real safety margin. Corrected to present both benchmarks honestly: bare
   feasibility (≈9.1 m/s) vs. a conventional 1.2×Vₛ safety margin (**≈10.9 m/s,
   +22%**) — the latter is the number that actually resolves the conflict, and the
   final selection is now stated as conditional on it rather than implied to be
   trivial. The S1223-vs-sd7037 wing-power ratio (~2.9x) was also reworded to avoid
   implying a full-vehicle endurance ratio, since motor/propeller efficiency,
   fuselage/tail drag, and avionics load are not modeled. No numeric value changed in
   either correction pass — both were presentation/interpretation corrections,
   confirmed by rerunning the full test suite and regenerating all affected outputs.

Full quantitative rationale, sensitivity analysis, and model limitations in
[results/milestone4_final_selection_report.md](../results/milestone4_final_selection_report.md).
