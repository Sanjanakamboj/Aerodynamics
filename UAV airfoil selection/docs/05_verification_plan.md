# 5. Verification Strategy

Generated polars are not trusted by default. Before any cross-airfoil comparison is used
for selection, the analysis pipeline itself must be shown to be numerically sound and
physically sensible. This is Milestone 1's entire scope.

## 5.1 XFOIL convergence diagnostics

- Every (airfoil, Re, α) run's convergence status is captured directly from XFOIL's own
  output (not inferred), and stored alongside the numeric results.
- Reported per case: number of points requested, number converged, α range over which
  convergence holds, and the first α (if any) where convergence fails approaching stall.
- A polar with a large non-converged gap in the middle of the operating range would be a
  red flag; a gap only right at/after the stall break is expected and physically meaningful.

## 5.2 Panel-count (grid) sensitivity

- One reference case (E387, Re = 2.0×10⁵, N_crit = 9) is run at **100, 160, 200, and 300**
  panels.
- Passing criterion: c_l and c_d at a fixed mid-range α (α = 4°) change by **less than ~1%**
  between 200 and 300 panels, confirming 200 panels (the value used for the full study,
  Section 3.3) is in the panel-independent regime rather than an arbitrary default.

## 5.3 Comparison against published experimental data (E387)

E387 at Re ≈ 2.0×10⁵ is the standard low-Re validation case in the literature (UIUC LSAT
program, NASA Langley LTPT, and it is the airfoil Drela himself used in early XFOIL
validation work) — this is *why* it was included as a candidate (Section 2), not only as
a competitor.

**Honesty note on data provenance:** the UIUC "Summary of Low-Speed Airfoil Data" volumes
that contain the point-by-point experimental table are a paid publication (not a freely
redistributable digital dataset), so this session compares against **published qualitative/
approximate benchmark values reported in the open low-Re aerodynamics literature**
(commonly cited for E387 at Re≈2×10⁵, N_crit≈9: C_lmax ≈ 1.1–1.2, stall α ≈ 11–13°,
zero-lift α ≈ −2°, minimum c_d in the low-drag bucket ≈ 0.008–0.010), rather than a
digitized point-for-point experimental table. This is flagged explicitly as an
**unresolved assumption** (Section 6 of the session report) with a concrete next step:
obtain and digitize the actual UIUC/NASA LTPT tabulated data (or an already-digitized
copy, e.g. from a reproducing academic paper) for a rigorous point-wise comparison. Using
approximate literature values for a sanity check is legitimate; presenting them as
precise ground truth would not be, so the code and report keep that distinction explicit.

## 5.4 Physical sanity checks (apply to every candidate, every run)

| Check | Expectation | Why |
|---|---|---|
| Lift-curve slope (linear region) | Close to thin-airfoil value 2π/rad ≈ 0.110/deg, typically slightly below for a real viscous section (~0.095–0.11/deg) | Fundamental aerodynamic sanity check independent of which airfoil |
| Zero-lift angle of attack | Negative for cambered sections, ≈ 0° for symmetric sections, more negative for more highly cambered sections (e.g. S1223 more negative than SD7037/E387) | Sign and relative ordering must match camber, or the geometry/panel setup is wrong |
| Drag polar shape | Smooth c_d(c_l) with a "bucket" of low drag around the design c_l for the laminar-flow-tailored sections (E387, SD7037), widening/rising away from it | Direct signature of laminar-to-turbulent transition behavior; its absence would suggest N_crit or paneling is wrong |
| Reynolds trend | c_d generally decreases and C_lmax generally increases (or at least does not collapse) with increasing Re, 1.2×10⁵ → 3.0×10⁵ | Basic boundary-layer physics; a reversed trend would indicate a setup error, not a real airfoil property |

## 5.5 What "verified" means for Milestone 1

Milestone 1 is considered verified when, for the E387 reference case:
1. Convergence diagnostics show a clean, understood polar (5.1).
2. Panel sensitivity confirms 200 panels is adequate (5.2).
3. Key polar features (C_lmax, stall α, zero-lift α, drag-bucket minimum) fall within the
   approximate literature-cited ranges (5.3) — understood as a sanity check, not exact
   validation, per the honesty note above.
4. All four sanity checks in 5.4 pass.

Only once this holds is the same pipeline trusted to run the full candidate × Re sweep
for the trade study (Milestone 2 onward).
