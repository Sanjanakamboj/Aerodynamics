# 1. Mission Definition and Operating Envelope

## 1.1 Mission concept

**Class:** Small hand-launched fixed-wing UAV, electric-powered, for aerial survey /
mapping / ISR-type missions. This class is chosen because it is common, well-documented,
sits squarely in the low-Reynolds-number regime where airfoil choice is *not* obvious
(unlike a large, fast, high-Re aircraft where almost any reasonable section works), and
has publicly available comparison points (many published UAVs of this size use E387,
SD7037, or Selig high-lift sections).

**Mission profile:**
1. Hand launch (no runway) → climb to altitude
2. Cruise at constant altitude to survey area (endurance/range driven)
3. Loiter / slow circling flight over the area of interest
4. Return cruise
5. Powered or belly-landing approach at low speed

The two aerodynamically distinct regimes that matter for airfoil selection are **cruise**
(minimum-drag-dominated, fixed CL set by weight and speed) and **low-speed / loiter-and-landing**
(maximum-lift and stall-behavior dominated). A good airfoil has to serve both, not just
whichever one has the higher peak L/D.

## 1.2 Preliminary aircraft characteristics (assumed)

These are self-consistent "reasonable small mapping UAV" numbers, not a specific existing
airframe. They are documented explicitly so every downstream number is traceable and so
the assumptions can be revisited later.

| Parameter | Symbol | Value | Rationale |
|---|---|---|---|
| Maximum take-off mass | m | 2.5 kg | Typical hand-launched mapping/survey UAV class |
| Weight | W | 24.53 N | m·g, g = 9.81 m/s² |
| Wingspan | b | 1.8 m | Hand-launchable, transportable |
| Aspect ratio | AR | 9 | Efficiency-oriented, still structurally practical for a foam/composite wing |
| Wing area | S | 0.36 m² | S = b²/AR |
| Reference (mean) chord | c | 0.20 m | c = S/b (untapered/rectangular idealization) |
| Cruise speed | V_cruise | 15 m/s (54 km/h) | Typical electric mapping UAV cruise |
| Low-speed / loiter–approach speed | V_low | 9 m/s (32 km/h) | ~1.3× stall-speed-class margin below cruise |
| Dash / upper speed | V_max | 22 m/s (79 km/h) | Wind-penetration and structural design case |
| Operating altitude | h | 0–1000 m MSL | Typical small-UAV operating ceiling; sea-level ISA used as the analysis baseline |
| Air density (baseline) | ρ | 1.225 kg/m³ | ISA sea level, 15 °C |
| Dynamic viscosity | μ | 1.81×10⁻⁵ Pa·s | ISA sea level |
| Speed of sound | a | 340 m/s | ISA sea level |

Rectangular-wing idealization is intentional for this stage: the goal is airfoil-level
comparison, not planform optimization. Taper/twist would change root/tip Reynolds number
slightly; that is noted as an unresolved simplification (Section 6).

## 1.3 Derived aerodynamic operating envelope

### Required lift coefficient (aircraft CL)

CL = W / (½ ρ V² S)

| Condition | V (m/s) | Aircraft C_L | Note |
|---|---|---|---|
| Low-speed / loiter | 9 | **1.37** | Near-CLmax end of the envelope; approach/loiter margin |
| Cruise (design point) | 15 | **0.49** | Primary sizing point — most flight time spent here |
| Dash | 22 | **0.23** | Low-lift, drag-sensitive end |

### Reynolds number (based on reference chord c = 0.20 m)

Re = ρ V c / μ

| Condition | V (m/s) | Re |
|---|---|---|
| Low-speed | 9 | **1.2 × 10⁵** |
| Cruise | 15 | **2.0 × 10⁵** |
| Dash | 22 | **3.0 × 10⁵** |

→ **Operating Reynolds range: Re ≈ 1.2×10⁵ – 3.0×10⁵**, design point **Re ≈ 2.0×10⁵**.
This is squarely in the low-Re regime where laminar separation bubbles, transitional
drag rise, and Re-sensitive CLmax are first-order effects — i.e., where airfoil choice
actually matters and where XFOIL's e^N transition model is both applicable and
necessary (see [03_analysis_methodology.md](03_analysis_methodology.md)).

### Mach number

M = V / a → **M ≈ 0.026 – 0.065** across the whole envelope.

Flow is effectively incompressible everywhere in this mission. Compressibility is **not**
a design driver; all analysis is run at M = 0. This is stated explicitly so it isn't
silently assumed later.

### Sectional (airfoil) C_l operating range

For a first pass we treat the 2-D sectional Cl as approximately equal to the 3-D aircraft
CL (a reasonable approximation for an untapered, unswept, moderate-AR wing near mid-span;
finite-wing corrections are deferred to a later milestone — see Section 6). Adding margin
for climb-out and maneuvering above steady loiter:

- **Primary comparison band: c_l ≈ 0.3 – 1.4**
- **Cruise design point: c_l ≈ 0.49**
- **High-lift end (approach/loiter/climb margin): c_l up to ≈ 1.4–1.5**, which also frames
  the CLmax requirement each candidate airfoil needs to clear with margin.

## 1.4 Summary — the operating envelope every candidate airfoil is judged against

| Quantity | Range | Design point |
|---|---|---|
| Reynolds number | 1.2×10⁵ – 3.0×10⁵ | 2.0×10⁵ |
| Mach number | 0.03 – 0.07 (incompressible) | ~0.04 |
| Sectional c_l | 0.3 – 1.4 | 0.49 (cruise) |

This table is the contract for every polar generated in this project: any candidate
airfoil is analyzed across this Re range and this α/c_l range, not just at one convenient
point.
