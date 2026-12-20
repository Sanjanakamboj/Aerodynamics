# UAV Airfoil Selection

**Selected airfoil: SD7037** — conditional on the mission accepting a higher low-speed
operating point — for a small hand-launched mapping/ISR UAV, chosen through a verified
XFOIL analysis pipeline, a corrected aerodynamic-validity and scorecard process, and a
finite-wing performance check — not a "run XFOIL on a few airfoils and take the highest
L/D" exercise, and not a selection that hides an inconvenient trade behind optimistic
wording.

![SD7037 leads at cruise; S1223 only overtakes far past the mission's cruise operating point](results/figures/m3_corrected_ld_vs_cl.png)

## Key result

- Strongest cruise performance of the four candidates for this mapping/ISR mission
- Estimated **finite-wing cruise L/D ≈ 26.6** under the stated wing-only model (profile
  + induced drag; excludes fuselage/tail/gear/interference/trim drag)
- Robust attached-flow performance across the full mission Reynolds-number range
  (1.0×10⁵–3.0×10⁵)
- Manageable pitching moment (lowest trim burden of the three efficient candidates)
- **Low-speed capability is the real trade, stated honestly, not minimized**: at the
  mission's original 9.0 m/s target, SD7037's preliminary proxy stall speed is
  ≈9.12 m/s — i.e. 9.0 m/s is *at or slightly below* that estimate, not a speed flown
  with margin. A conventional 1.2×Vₛ safety margin requires **≈10.9 m/s (+22%)** — a
  real, non-trivial revision to the assumed approach/loiter speed, not switching
  airfoils. The selection holds *provided* that revision is operationally acceptable.
- **S1223 rejected as runner-up for the stated mission**, not because its high-lift
  capability isn't real: it comes with ~5× cruise drag, ~2.9× modeled wing
  aerodynamic power at cruise (strongly unfavorable for endurance, though not a direct
  full-vehicle endurance ratio — motor/prop efficiency, fuselage/tail drag, and
  avionics load aren't modeled), and ~2× trim burden — paid continuously across the
  mission's cruise-dominated flight time, for a stall-speed proxy advantage that only
  matters briefly at approach. If a genuinely margined low-speed capability near 9 m/s
  becomes a hard requirement, S1223 is the more serious alternative, not a fallback.

**Read with precision, not overclaiming:**
- XFOIL's near-stall $c_{l,max}$ (including S1223's ≈2.30) is **not experimentally
  validated** — it is the solver's best estimate in a regime where its boundary-layer
  closure is known to be least reliable.
- Every stall-speed number in this project is a **preliminary proxy** (2-D $c_{l,max}$
  substituted for an unmeasured finite-wing $C_{L,max}$), never a validated prediction,
  and is reported at two distinct benchmarks (bare feasibility vs. a conventional
  safety margin) rather than one number that could be read as "solved."
- The finite-wing L/D estimate is a **wing-level** number (profile + induced drag
  only) — not a complete-aircraft drag prediction.
- S1223's higher modeled wing cruise power is **not** presented as a full-vehicle
  endurance ratio.

## The story

1. **[Mission definition](docs/01_mission_and_operating_envelope.md)** — a 2.5 kg
   hand-launched mapping UAV, AR-9 wing, cruise at 15 m/s, loiter/approach at ~9 m/s.
2. **[Reynolds-number envelope](docs/01_mission_and_operating_envelope.md#13-derived-aerodynamic-operating-envelope)**
   — derived from first principles: Re ≈ 1.0–3.0×10⁵, squarely in the low-Re regime
   where laminar separation bubbles and transition make airfoil choice actually matter.
3. **[Four deliberately diverse candidates](docs/02_candidate_airfoils.md)** — NACA
   2412 (conventional baseline), Eppler E387 (low-Re validation anchor), SD7037
   (practical low-Re workhorse), S1223 (high-lift extreme) — chosen to span real design
   trade-offs, not near-duplicate sections.
4. **[Verified XFOIL automation](results/milestone1_verification_report.md)** — a
   reproducible pipeline (convergence diagnostics, panel-count sensitivity,
   reproducibility checks, physical sanity checks) built and verified on a reference
   case *before* being trusted for comparison.
5. **[A solver-state failure, found and fixed](results/milestone2_dataset_report.md)**
   — running the verified pipeline on all 4×6 candidate/Reynolds combinations
   exposed a real bug: S1223's convergence collapsed non-monotonically across Reynolds
   number (2%→100%) due to boundary-layer warm-start contamination cascading from one
   difficult point. Diagnosed with a targeted rerun, fixed with an additive opt-in
   solver flag, fully documented rather than silently patched.
6. **[Aerodynamic-validity correction](results/milestone3_corrected_report.md)** —
   every polar point classified into attached/near-stall/post-stall confidence bands,
   derived from each polar's own shape (lift-curve departure, the $C_{l,max}$ rollover,
   premature non-monotonicity) — not manual point deletion. Result: no headline number
   changed, but $C_{l,max}$ was confirmed structurally near-stall data for *every*
   candidate, while the metrics that actually drove the ranking (cruise drag, cruise
   L/D, cruise pitching moment) were confirmed already attached-flow and trustworthy.
7. **Scorecard correction** — replaced candidate-relative min-max normalization (which
   stretched a 5% real difference to fill the same [0,1] range as a 400% one) with
   requirement-anchored scaling ($C_{l,max}$ vs. the mission's stated 1.37 $c_l$) and
   ratio-based scaling elsewhere. SD7037 led *more* decisively after the fix, not less.
8. **[Finite-wing analysis](results/milestone4_final_selection_report.md)** — a
   documented Prandtl lifting-line correction (induced drag, finite-wing L/D, a
   preliminary stall-speed proxy), independently re-verified by hand and covered by
   12 dedicated unit tests. A first draft of this analysis treated a small (~5.6%)
   speed-assumption increase as resolving SD7037's low-speed shortfall — a follow-up
   review caught that this only reached a *zero-margin* speed, not a safe one, and the
   report was corrected to present the honest comparison: bare feasibility (≈9.1 m/s)
   vs. a conventional 1.2× safety margin (≈10.9 m/s, +22%). The selection is now
   stated as conditional on that larger, correctly-sized revision.
9. **[Final selection](results/milestone4_final_selection_report.md#10-final-airfoil-selection)**
   — **SD7037, conditional on accepting the ~22% higher margined approach speed**;
   runner-up **S1223** (the more serious alternative, not a fallback, if a low approach speed becomes a
   hard, non-negotiable mission constraint).

## Repository layout

```
src/uav_airfoil/
  geometry.py         # load/validate airfoil coordinate files
  xfoil_runner.py      # reproducible XFOIL subprocess invocation + convergence capture
  parsing.py           # parse XFOIL polar output into pandas DataFrames
  metrics.py            # lift-curve slope, CLmax, drag-bucket, L/D-at-CL, Re-sensitivity,
                         # isolated-spike outlier screen
  validity.py             # attached/near-stall/post-stall polar confidence classification
  finite_wing.py            # Prandtl lifting-line: induced drag, finite-wing L/D, stall speed
  plotting.py                 # verification/comparison/scorecard plot generation
data/
  airfoils/*.dat        # candidate airfoil coordinates (UIUC database, Selig format)
  polars/                # M1 reference-case polar CSVs
    raw/                   # M2 raw per-case XFOIL solver output (gitignored, regenerable)
  processed/             # tidy datasets: points_dataset(_with_validity), summary_metrics,
                          # convergence_summary, continuity_flags, m3_*/m4_* scorecard CSVs
results/
  figures/                # portfolio figures (M1 verification, M2 diagnostics, M3/M4 scorecards)
    archive/                 # superseded pre-correction figures, kept for transparency
  milestone1_verification_report.md
  milestone2_dataset_report.md
  milestone3_scorecard_report.md      # superseded -- see milestone3_corrected_report.md
  milestone3_corrected_report.md
  milestone4_final_selection_report.md
scripts/                  # one entry point per milestone/correction pass (see below)
tests/                     # pytest suite: unit tests (geometry/parsing/metrics/validity/
                            # finite_wing) + xfoil_runner integration tests (auto-skipped
                            # without xfoil on PATH)
```

## Documentation index

| Doc | Contents |
|---|---|
| [docs/01_mission_and_operating_envelope.md](docs/01_mission_and_operating_envelope.md) | Mission, aircraft assumptions, derived Re/Mach/C_L envelope |
| [docs/02_candidate_airfoils.md](docs/02_candidate_airfoils.md) | The 4 candidate airfoils and why each is included |
| [docs/03_analysis_methodology.md](docs/03_analysis_methodology.md) | XFOIL fidelity decisions: N_crit, sweeps, convergence policy, 2D-vs-3D scope |
| [docs/04_selection_criteria.md](docs/04_selection_criteria.md) | The 8 criteria the selection was judged against — fixed before seeing results |
| [docs/05_verification_plan.md](docs/05_verification_plan.md) | How the pipeline is verified before it's trusted |
| [docs/06_milestones.md](docs/06_milestones.md) | Full project history and current status |
| [results/milestone1_verification_report.md](results/milestone1_verification_report.md) | E387 reference-case verification |
| [results/milestone2_dataset_report.md](results/milestone2_dataset_report.md) | Full 4×6 dataset build + the found-and-corrected S1223 solver artifact |
| [results/milestone3_corrected_report.md](results/milestone3_corrected_report.md) | Validity-mask audit, corrected scorecard — **authoritative M3 result** |
| [results/milestone4_final_selection_report.md](results/milestone4_final_selection_report.md) | Finite-wing analysis, SD7037-vs-S1223 trade, **final selection** |

## Running it

```bash
pip install -r requirements.txt
python3 scripts/run_milestone1_verification.py
python3 scripts/run_milestone2_dataset.py              # ~10 min: 24 XFOIL sweeps
python3 scripts/run_milestone3_scorecard.py             # seconds: reads data/processed/ only
python3 scripts/run_milestone3_validity_correction.py   # seconds: reads data/processed/ only
python3 scripts/run_milestone4_final_selection.py       # seconds: reads data/processed/ only
pytest tests/
```

Requires the `xfoil` binary on `PATH` for Milestones 1–2 and the `xfoil_runner`
integration tests; Milestones 3–4 and everything else run without it.

Note: `run_milestone3_scorecard.py` regenerates its own now-superseded figures
directly into `results/figures/`; move them to `results/figures/archive/` afterward
if you're regenerating a clean tree (see [`results/figures/archive/README.md`](results/figures/archive/README.md)).
Figure regeneration is deterministic within a fixed `matplotlib` version (pinned in
`requirements.txt`) — confirmed via a byte-identical rerun; a different matplotlib
version will produce visually equivalent but not pixel-identical PNGs.

## Model scope and limitations

- 2-D sectional analysis (XFOIL, panel method + integral boundary-layer closure);
  finite-wing corrections are classical linear lifting-line theory (Prandtl) — neither
  models 3-D stall progression or separated flow.
- No fuselage, tail, landing-gear, interference, or trim drag anywhere in the
  finite-wing estimates — wing-only.
- No spanwise loading solver (Schrenk/numerical lifting-line) — the $c_l \approx C_L$
  approximation used to connect 2-D and 3-D quantities is a documented simplification,
  most consequential near $C_{L,max}$.
- N_crit=9 (M1) models a low-turbulence, wind-tunnel-like environment; real outdoor
  free flight would see earlier transition.
- Mass, Oswald efficiency, and the CLmax-proxy sensitivity band are engineering
  assumptions, not measured or independently derived values.

Full details in [results/milestone4_final_selection_report.md §11](results/milestone4_final_selection_report.md).
