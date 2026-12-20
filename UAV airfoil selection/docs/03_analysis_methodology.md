# 3. Analysis Method and Fidelity

## 3.1 Method: 2-D viscous panel method (XFOIL)

**XFOIL 6.99** is used for all sectional (2-D) aerodynamic analysis. This is an
appropriate, not just convenient, choice for this problem:

- XFOIL couples a linear-vorticity panel method with an integral boundary-layer
  formulation and an e^N transition model, and is specifically validated (by its author,
  Mark Drela, and by decades of subsequent literature) in the **Re = 10⁴–10⁷ range with
  significant laminar flow** — exactly the regime here (Re ≈ 1.2–3.0×10⁵).
- At these Reynolds numbers, laminar separation bubbles and transition location are
  first-order drag and stall drivers. A method that cannot model transition (e.g. a naive
  inviscid panel method, or a fully-turbulent RANS closure not tuned for transition)
  would misrank exactly the airfoils this study cares about.
- It is **not** appropriate near/through stall in a quantitatively precise sense — XFOIL's
  boundary-layer formulation breaks down under strong separation, and convergence
  failure there is itself diagnostic information, not just noise to discard (see
  [05_verification_plan.md](05_verification_plan.md)).

### 2-D vs. 3-D — explicitly separated

Everything XFOIL produces here (c_l, c_d, c_m, transition location) is a **2-D infinite-wing
sectional coefficient**. It is **not** the finite aircraft's C_L, C_D, or L/D. Effects
deliberately *excluded* at this stage:

- Induced drag (finite-span downwash) — dominant for a real AR-9 wing's total drag budget.
- Spanwise lift distribution / 3-D stall progression (tip vs. root stall).
- Fuselage, tail, and interference drag.

Sectional c_l is used as a stand-in for aircraft C_L only via the approximation stated in
Section 1.3 (reasonable near mid-span for this planform, not exact). **Connecting 2-D
polars to actual 3-D aircraft performance is explicitly deferred to a later milestone**
(lifting-line or VLM wing model) — see [06_milestones.md](06_milestones.md), Milestone 5.
Reporting a 2-D L/D number as if it were the aircraft's L/D would be a real, common error;
this project avoids it by construction.

## 3.2 Transition / turbulence assumption: N_crit

XFOIL's e^N transition criterion requires a critical amplification factor N_crit, which
stands in for freestream/environmental turbulence intensity. This is chosen, not defaulted:

- **N_crit = 9** is used as the **primary** value. This corresponds to a low-turbulence
  wind-tunnel-like environment and — critically — **matches the convention used in the
  UIUC Low-Speed Airfoil Tests / NASA LTPT literature**, which is what Milestone 1's
  reference-data comparison is checked against. Using a matched N_crit is a precondition
  for that comparison to mean anything.
- A real free-flying UAV in outdoor turbulence, propeller wash, or gusty conditions would
  see **earlier** transition, corresponding to a **lower** effective N_crit (commonly
  N_crit ≈ 5–7 is used for "rough/outdoor" small-UAV analysis in the literature).
- **Decision:** run the verification and baseline comparison at N_crit = 9 (Milestone 1),
  and treat N_crit sensitivity (9 vs. ~6) as an explicit robustness axis in the trade study
  (Milestone 3/4), not a single silently-chosen number. This is listed as an unresolved
  assumption in the session report.

## 3.3 Sweep definition

| Axis | Values | Rationale |
|---|---|---|
| Angle of attack | −4° to 16°, Δα = 0.5° | Fine enough to resolve C_lmax and the stall break, not just a coarse trend line |
| Reynolds number | 1.0×10⁵, 1.2×10⁵, 1.5×10⁵, 2.0×10⁵, 2.5×10⁵, 3.0×10⁵ | Brackets and slightly exceeds the mission envelope (1.2–3.0×10⁵) so Re-trends are visible with margin on both ends |
| Mach | 0 (incompressible) | Justified in [01_mission_and_operating_envelope.md](01_mission_and_operating_envelope.md) — M ≤ 0.07 everywhere in this mission |
| N_crit | 9 (primary), ~6 (sensitivity check) | Section 3.2 |
| Paneling | 200 panels, XFOIL PANE-refined (extra density at LE/TE) | Chosen after an explicit panel-count sensitivity check, not by default — see Milestone 1 verification |

## 3.4 Convergence handling

XFOIL's viscous solver can fail to converge, especially approaching stall and through
separation. The convergence policy for this project:

1. Each (airfoil, Re, α) point is run with a bounded iteration count (200 XFOIL internal
   iterations).
2. XFOIL's own convergence report (`VISCAL:  Convergence failed` vs. a converged solution)
   is captured, not just the numeric output — a converged-looking number from a
   non-converged solve is worse than a visible gap in the polar.
3. Non-converged points are **flagged and excluded from quantitative comparison**, not
   silently kept or silently dropped. The α at which convergence first fails is itself
   used as an approximate/conservative stall indicator when it happens near the C_lmax
   region, cross-checked against the c_l–α curve break.
4. Sequential (α-marching) initialization is used within a Reynolds sweep — each α run
   seeds off the previous converged solution — since this measurably improves convergence
   through the moderate-α range compared to cold-starting every point; this is standard
   XFOIL practice, and is validated in Milestone 1 by cross-checking against a subset of
   independently (cold-start) initialized points.
