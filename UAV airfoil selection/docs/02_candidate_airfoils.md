# 2. Candidate Airfoil Set

Four airfoils, chosen to span genuinely different aerodynamic design philosophies at
Re ≈ 1–3×10⁵, not four minor variations of the same shape. Each earns its place in the
comparison for a distinct reason.

| Airfoil | t/c | Camber | Design intent | Why it's in this study |
|---|---|---|---|---|
| **NACA 2412** | 12% | 2% moderate | 1930s general-aviation section, not low-Re-optimized | **Conventional baseline.** Everything about it is well-documented at high Re; putting it at Re~2×10⁵ tests whether "conventional" sections degrade badly outside their design regime — a real, common mistake in amateur UAV design. |
| **Eppler E387** | 9.1% | Moderate, laminar-flow tailored | Purpose-designed low-Re laminar-flow research section (Eppler, 1980s) | **Validation anchor.** E387 is the standard low-Re benchmark airfoil in the literature (UIUC LSAT program, NASA LTPT, multiple XFOIL validation studies) precisely because so much wind-tunnel data exists on it at Re = 1–3×10⁵. Its role in this project is as much methodological (verification reference, Milestone 1) as competitive. |
| **Selig-Donovan SD7037** | 9.2% | Moderate camber, docile stall | Purpose-designed for RC sailplanes / small UAVs at low Re | **Practical low-Re workhorse.** Widely flown on real small UAVs and sailplanes; known for a relatively gentle, trailing-edge-type stall and good off-design behavior rather than a razor-sharp optimum — a useful contrast to a laminar-bucket-optimized section like E387. |
| **Selig S1223** | 12.1% | High camber, high-lift | Purpose-designed high-lift low-Re section (Selig & Guglielmo, 1997) | **High-lift extreme.** Very high C_lmax by design, at the cost of higher drag and larger, more negative pitching moment. Included specifically to stress-test the selection criteria across an aircraft-relevant trade (loiter/approach margin vs. cruise efficiency vs. trim drag) rather than letting one axis (peak L/D) dominate. |

## Why this set, not a longer or shorter one

- **Four is enough to be a real trade study** (span conventional vs. low-Re-optimized,
  moderate vs. high camber, benign vs. sharp stall, docile vs. aggressive high-lift) **without**
  padding the project with near-duplicate sections (e.g. adding SD7062 or E393 alongside
  SD7037/E387 would mostly repeat the same story).
- **Every candidate operates in the same Re/α/c_l envelope** defined in
  [01_mission_and_operating_envelope.md](01_mission_and_operating_envelope.md), so
  comparisons are apples-to-apples.
- **Thickness range (9.1–12.1%)** is realistic for a small built-up or molded composite
  wing with an internal spar — thin enough to be efficient, thick enough to be
  manufacturable, which keeps "practical considerations" in Section 5's criteria
  grounded rather than abstract.

## Geometry source

All four coordinate files are taken from the **UIUC Airfoil Coordinates Database**
(Selig et al., University of Illinois), the standard, citable source for airfoil
geometry used throughout the low-Re aerodynamics literature (and the same source used by
XFOIL, AeroSandbox, and most academic low-Re studies). Coordinates are stored verbatim
in `data/airfoils/*.dat` (Selig format: upper surface TE→LE, then lower surface LE→TE).
