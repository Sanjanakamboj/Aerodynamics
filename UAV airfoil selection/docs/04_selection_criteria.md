# 4. Selection Criteria (defined before results)

These are fixed **before** any cross-airfoil comparison is run, precisely so the final
selection is traceable to stated engineering requirements rather than reverse-engineered
from whichever airfoil happens to "win" on one convenient metric. No winner is declared in
this session.

| # | Criterion | Metric | Why it matters for this mission |
|---|---|---|---|
| 1 | Cruise efficiency | L/D at c_l ≈ 0.49 (cruise design point, Re ≈ 2.0×10⁵) | Aircraft spends most of its flight time in cruise; this is the single largest lever on endurance/range. Deliberately evaluated *at the design c_l*, not at whatever c_l gives each airfoil's own (L/D)max — those are not the same point and conflating them is the exact mistake this project is designed to avoid. |
| 2 | Cruise drag | c_d at c_l ≈ 0.49 | Direct, separate check on drag itself (not just the L/D ratio, which can hide a high-drag/high-lift compensating pair) |
| 3 | Maximum lift | C_lmax, and margin above the loiter/approach requirement (c_l ≈ 1.37, Section 1.3) | Sets the achievable stall speed / approach speed margin; a design constraint, not just a nice-to-have |
| 4 | Stall character | Shape of c_l–α near C_lmax (progressive/rounded vs. abrupt drop), and behavior of c_m at stall | Abrupt leading-edge stall on a small, low-inertia hand-launched UAV is a real safety/handling issue at low altitude; a gentler trailing-edge-type stall is preferred even if peak C_lmax is nominally similar |
| 5 | Pitching moment | c_m about the quarter-chord across the operating α range | Drives tail sizing and trim drag; a more negative (nose-down) c_m needs more tail download to trim, which adds trim drag not captured by the 2-D polar alone |
| 6 | Reynolds-number sensitivity | Change in L/D-at-cruise-c_l and C_lmax from Re = 1.2×10⁵ to 3.0×10⁵ | An airfoil that performs well only at one Re is a narrower, more fragile design choice than one that degrades gracefully across the whole envelope |
| 7 | Envelope robustness | c_d and c_l/c_d behavior swept across the full c_l ≈ 0.3–1.4 band, not just at the single cruise point | The aircraft does not fly at one c_l; a section that is excellent at exactly c_l = 0.49 but poor elsewhere is a worse real-world choice than one that is very good across the band |
| 8 | Practical / manufacturing | Thickness (spar depth, structural practicality), qualitative build complexity implied by camber/geometry | A section with negligible aerodynamic advantage but much harder to build (thin, highly cambered, reflexed) is not automatically the right choice for a small hand-built or short-run UAV |

## Explicitly *not* the criterion

**(L/D)max alone** — the peak of each airfoil's own L/D curve, wherever it happens to
occur — is intentionally **not** used as a standalone ranking metric. Two airfoils can have
similar (L/D)max at completely different c_l, only one of which is anywhere near this
aircraft's actual cruise condition. Criterion 1 above evaluates L/D *at the mission's
c_l*, which is the metric that actually matters here.

## How these will be combined (planned for Milestone 4)

No numeric weighting is fixed yet — that would itself be an implicit pre-decision.
Milestone 4 will present all eight criteria per candidate as a scorecard/table, discuss
the trade-offs explicitly (e.g. S1223's likely high-lift/high-drag/high-trim-drag profile
vs. E387's or SD7037's likely cruise-efficient/lower-C_lmax profile), and select based on
stated mission priorities (this is a cruise/endurance-dominated mapping mission, so
criteria 1/2/6/7 are expected to be weighted more heavily than criterion 3 — but that
expectation will be checked against actual data, not assumed).
