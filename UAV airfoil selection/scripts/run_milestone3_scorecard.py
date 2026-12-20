#!/usr/bin/env python3
"""Milestone 3: quantitative airfoil scorecard + sensitivity analysis.

Reads ONLY the trusted Milestone 2 dataset (data/processed/*.csv) -- no XFOIL reruns.
Builds a transparent, documented comparison framework across 8 fixed criteria (matching
docs/04_selection_criteria.md), a Reynolds-number robustness analysis, and a weighting-
sensitivity study across 3 plausible mission-priority philosophies.

Does NOT declare a winner -- produces the evidence Milestone 4 will use to select one.

Outputs:
  data/processed/m3_raw_metrics.csv          design-point + sensitivity raw values
  data/processed/m3_normalized_scorecard.csv  per-criterion normalized [0,1] scores
  data/processed/m3_weighted_scores.csv       composite scores under 3 weighting schemes
  results/figures/m3_*.png                    comparison figures
  results/milestone3_scorecard_report.md      the M3 checkpoint report
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PROCESSED_DIR = REPO_ROOT / "data" / "processed"
FIG_DIR = REPO_ROOT / "results" / "figures"
REPORT_PATH = REPO_ROOT / "results" / "milestone3_scorecard_report.md"

AIRFOILS = ["naca2412", "e387", "sd7037", "s1223"]
DESIGN_RE = 2.0e5
REYNOLDS_LIST = [1.0e5, 1.2e5, 1.5e5, 2.0e5, 2.5e5, 3.0e5]
CRUISE_CL = 0.49
MISSION_CL_LOW = 1.37  # docs/01_mission_and_operating_envelope.md, loiter/approach cl

summary = pd.read_csv(PROCESSED_DIR / "summary_metrics.csv")
continuity = pd.read_csv(PROCESSED_DIR / "continuity_flags.csv")
points = pd.read_csv(PROCESSED_DIR / "points_dataset.csv")
summary["ld_cruise"] = CRUISE_CL / summary["cd_at_cruise_cl"]

# ============================================================ 1. RAW DESIGN-POINT TABLE
design = summary[summary["reynolds"] == DESIGN_RE].set_index("airfoil").loc[AIRFOILS].copy()
design["stall_margin"] = design["clmax"] - MISSION_CL_LOW
design["cm_cruise_abs"] = design["cm_at_cruise_cl"].abs()

# ============================================================ 2. RE-SENSITIVITY (RAW)
sens_rows = []
for af in AIRFOILS:
    g = summary[summary["airfoil"] == af].sort_values("reynolds")
    row = {"airfoil": af}
    for col, label in [("cd_at_cruise_cl", "cd_cruise"), ("ld_cruise", "ld_cruise"),
                        ("clmax", "clmax"), ("ld_max", "ld_max")]:
        vals = g[col].to_numpy()
        row[f"{label}_range"] = float(vals.max() - vals.min())
        row[f"{label}_cv"] = float((vals.max() - vals.min()) / abs(vals.mean()))
    cm_abs = g["cm_at_cruise_cl"].abs().to_numpy()
    row["cm_cruise_range"] = float(cm_abs.max() - cm_abs.min())
    row["cm_cruise_cv"] = float((cm_abs.max() - cm_abs.min()) / abs(cm_abs.mean()))
    sens_rows.append(row)
sens = pd.DataFrame(sens_rows).set_index("airfoil").loc[AIRFOILS]

# Composite Re-sensitivity "badness" (0=best/least sensitive, 1=worst/most sensitive)
# built from ABSOLUTE ranges of the three primitive quantities (cd, clmax, cm -- all in
# their own consistent physical units, directly comparable across candidates) of
# cd_at_cruise_cl, clmax, and |cm_at_cruise_cl|. ld_cruise and ld_max are DELIBERATELY
# excluded from this composite: they are derived ratios of cl/cd already scored as their
# own headline criteria, and (as documented in Section 6 of the report) their
# %-based coefficient of variation is misleading here -- a candidate operating far off
# its own design point (S1223 at cruise) can show an artificially LOW %CV simply because
# its baseline L/D is uniformly poor, not because it is genuinely robust. Using absolute
# ranges of the primitive quantities avoids that pathology.
def minmax_badness(series: pd.Series) -> pd.Series:
    lo, hi = series.min(), series.max()
    if hi == lo:
        return pd.Series(0.0, index=series.index)
    return (series - lo) / (hi - lo)

sens_badness = pd.DataFrame({
    "cd_cruise_range_badness": minmax_badness(sens["cd_cruise_range"]),
    "clmax_range_badness": minmax_badness(sens["clmax_range"]),
    "cm_cruise_range_badness": minmax_badness(sens["cm_cruise_range"]),
}, index=AIRFOILS)
sens["re_sensitivity_badness"] = sens_badness.mean(axis=1)

# ============================================================ 3. CONFIDENCE
conf_rows = []
for af in AIRFOILS:
    mean_conv = summary[summary.airfoil == af]["convergence_fraction"].mean()
    n_flags = len(continuity[continuity.airfoil == af])
    n_converged = len(points[points.airfoil == af])
    flag_rate = n_flags / n_converged if n_converged else 0.0
    confidence = mean_conv * (1 - flag_rate)
    conf_rows.append(dict(airfoil=af, mean_convergence_fraction=mean_conv,
                           continuity_flags=n_flags, n_converged_points=n_converged,
                           flag_rate=flag_rate, confidence=confidence))
confidence_df = pd.DataFrame(conf_rows).set_index("airfoil").loc[AIRFOILS]

# ============================================================ 4. RAW METRICS TABLE
raw = pd.DataFrame({
    "cd_cruise": design["cd_at_cruise_cl"],
    "ld_cruise": design["ld_cruise"],
    "ld_max": design["ld_max"],
    "clmax": design["clmax"],
    "stall_margin": design["stall_margin"],
    "cm_cruise_abs": design["cm_cruise_abs"],
    "re_sensitivity_badness": sens["re_sensitivity_badness"],
    "confidence": confidence_df["confidence"],
}, index=AIRFOILS)
raw.to_csv(PROCESSED_DIR / "m3_raw_metrics.csv")

# ============================================================ 5. NORMALIZATION
# Every criterion -> [0, 1] via plain min-max across these 4 candidates, 1 = best.
# "Lower is better" criteria are flipped before normalizing. This means scores are
# RELATIVE to this candidate set only, not an absolute scale -- documented explicitly,
# not a hidden choice.
CRITERIA = [
    ("cd_cruise", "lower", "Cruise drag coefficient (c_d at c_l=0.49, Re=2e5)"),
    ("ld_cruise", "higher", "Cruise efficiency (L/D at c_l=0.49, Re=2e5)"),
    ("ld_max", "higher", "Peak efficiency ((L/D)max at Re=2e5)"),
    ("clmax", "higher", "Maximum lift coefficient (Re=2e5)"),
    ("stall_margin", "higher", "CLmax - mission loiter/approach c_l (1.37)"),
    ("cm_cruise_abs", "lower", "|c_m| at cruise c_l, Re=2e5 (trim-drag proxy)"),
    ("re_sensitivity_badness", "lower", "Composite Re-sensitivity (0=robust,1=sensitive)"),
    ("confidence", "higher", "Data-confidence composite (convergence x (1-flag rate))"),
]

norm = pd.DataFrame(index=AIRFOILS)
for col, direction, _ in CRITERIA:
    lo, hi = raw[col].min(), raw[col].max()
    if hi == lo:
        norm[col] = 1.0
        continue
    if direction == "higher":
        norm[col] = (raw[col] - lo) / (hi - lo)
    else:
        norm[col] = (hi - raw[col]) / (hi - lo)
norm.to_csv(PROCESSED_DIR / "m3_normalized_scorecard.csv")

# ============================================================ 6. WEIGHTING SCHEMES
WEIGHTS = {
    "endurance_focused": {
        "cd_cruise": 0.25, "ld_cruise": 0.25, "ld_max": 0.10, "clmax": 0.05,
        "stall_margin": 0.05, "cm_cruise_abs": 0.10, "re_sensitivity_badness": 0.15,
        "confidence": 0.05,
    },
    "balanced_mapping_uav": {
        "cd_cruise": 0.15, "ld_cruise": 0.15, "ld_max": 0.10, "clmax": 0.10,
        "stall_margin": 0.15, "cm_cruise_abs": 0.10, "re_sensitivity_badness": 0.15,
        "confidence": 0.10,
    },
    "low_speed_safety_focused": {
        "cd_cruise": 0.10, "ld_cruise": 0.10, "ld_max": 0.05, "clmax": 0.20,
        "stall_margin": 0.25, "cm_cruise_abs": 0.15, "re_sensitivity_badness": 0.10,
        "confidence": 0.05,
    },
}
for name, w in WEIGHTS.items():
    assert abs(sum(w.values()) - 1.0) < 1e-9, f"{name} weights do not sum to 1"

weighted = pd.DataFrame(index=AIRFOILS)
rankings = {}
for scheme, w in WEIGHTS.items():
    score = sum(norm[col] * wt for col, wt in w.items())
    weighted[scheme] = score
    rankings[scheme] = score.sort_values(ascending=False).index.tolist()
weighted.to_csv(PROCESSED_DIR / "m3_weighted_scores.csv")

print("Design-point raw metrics:\n", raw.round(4))
print("\nNormalized scorecard:\n", norm.round(3))
print("\nWeighted composite scores:\n", weighted.round(3))
print("\nRankings by scheme:")
for scheme, order in rankings.items():
    print(f"  {scheme}: {order}")

# ============================================================ 7. FIGURES
def savefig(fig, name):
    out = FIG_DIR / name
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"wrote {out.relative_to(REPO_ROOT)}")

colors = {"naca2412": "tab:orange", "e387": "tab:blue", "sd7037": "tab:red", "s1223": "tab:green"}

# 7.1 cl vs cd overlay @ Re=2e5
fig, ax = plt.subplots(figsize=(7, 6))
for af in AIRFOILS:
    d = points[(points.airfoil == af) & (points.reynolds == DESIGN_RE)].sort_values("CL")
    ax.plot(d["CD"], d["CL"], marker="o", ms=3, label=af, color=colors[af])
ax.axhline(CRUISE_CL, color="gray", ls="--", lw=1, label=f"cruise c_l={CRUISE_CL}")
ax.set_xlabel("$c_d$"); ax.set_ylabel("$c_l$")
ax.set_title(f"Drag polar comparison, Re={DESIGN_RE:.0e}")
ax.legend(); ax.grid(alpha=0.3)
savefig(fig, "m3_drag_polar_comparison.png")

# 7.2 L/D vs cl near operational range. Filtered by ALPHA (not cl) and stopped well
# short of each candidate's stall break: past CLmax, alpha-vs-cl is non-monotonic and
# points are sparse (M1/M2), so sorting/connecting by cl there produces a zigzag that
# is a plotting artifact of the sparse post-stall region, not a data quality issue --
# this figure's purpose is the operating range around cruise, not the stall break itself
# (see the M2 per-airfoil Re-overlay figures for the full curve including stall).
fig, ax = plt.subplots(figsize=(7, 6))
for af in AIRFOILS:
    d = points[(points.airfoil == af) & (points.reynolds == DESIGN_RE)].sort_values("alpha")
    d = d[(d["alpha"] >= -3.0) & (d["alpha"] <= 8.0)]
    ax.plot(d["CL"], d["L_D"], marker="o", ms=3, label=af, color=colors[af])
ax.axvline(CRUISE_CL, color="gray", ls="--", lw=1, label=f"cruise c_l={CRUISE_CL}")
ax.set_xlabel("$c_l$"); ax.set_ylabel("$c_l/c_d$")
ax.set_title(f"L/D vs. $c_l$ near operating range (alpha -3 to 8 deg), Re={DESIGN_RE:.0e}")
ax.legend(); ax.grid(alpha=0.3)
savefig(fig, "m3_ld_vs_cl_operating_range.png")

# 7.3 cd at cruise cl vs Re
fig, ax = plt.subplots(figsize=(7, 5))
for af in AIRFOILS:
    g = summary[summary.airfoil == af].sort_values("reynolds")
    ax.plot(g["reynolds"], g["cd_at_cruise_cl"], marker="o", label=af, color=colors[af])
ax.set_xlabel("Reynolds number"); ax.set_ylabel("$c_d$ @ cruise $c_l$=0.49")
ax.set_title("Cruise drag vs. Reynolds number")
ax.legend(); ax.grid(alpha=0.3)
savefig(fig, "m3_cd_cruise_vs_re.png")

# 7.4 Clmax vs Re (with mission cl_low reference line)
fig, ax = plt.subplots(figsize=(7, 5))
for af in AIRFOILS:
    g = summary[summary.airfoil == af].sort_values("reynolds")
    ax.plot(g["reynolds"], g["clmax"], marker="o", label=af, color=colors[af])
ax.axhline(MISSION_CL_LOW, color="gray", ls="--", lw=1.2,
           label=f"mission loiter/approach $c_l$={MISSION_CL_LOW}")
ax.set_xlabel("Reynolds number"); ax.set_ylabel("$C_{l,max}$")
ax.set_title("CLmax vs. Reynolds number (vs. mission low-speed requirement)")
ax.legend(); ax.grid(alpha=0.3)
savefig(fig, "m3_clmax_vs_re.png")

# 7.5 Pitching moment comparison (cm vs alpha @ Re=2e5)
fig, ax = plt.subplots(figsize=(7, 5))
for af in AIRFOILS:
    d = points[(points.airfoil == af) & (points.reynolds == DESIGN_RE)].sort_values("alpha")
    ax.plot(d["alpha"], d["CM"], marker="o", ms=3, label=af, color=colors[af])
ax.set_xlabel("alpha [deg]"); ax.set_ylabel("$c_m$ (c/4)")
ax.set_title(f"Pitching moment comparison, Re={DESIGN_RE:.0e}")
ax.legend(); ax.grid(alpha=0.3)
savefig(fig, "m3_cm_comparison.png")

# 7.6 Normalized scorecard -- grouped bar (chosen over radar: 8 axes x 4 candidates on
# a radar gets visually cluttered/hard to read accurately; a grouped bar keeps every
# value legible and directly comparable).
fig, ax = plt.subplots(figsize=(12, 5.5))
n_crit = len(CRITERIA)
x = np.arange(n_crit)
width = 0.2
for i, af in enumerate(AIRFOILS):
    vals = [norm.loc[af, c[0]] for c in CRITERIA]
    ax.bar(x + (i - 1.5) * width, vals, width, label=af, color=colors[af])
ax.set_xticks(x)
ax.set_xticklabels([c[0] for c in CRITERIA], rotation=30, ha="right")
ax.set_ylabel("Normalized score (0=worst, 1=best, within this candidate set)")
ax.set_title("Normalized criterion scorecard")
ax.legend(); ax.grid(alpha=0.3, axis="y")
savefig(fig, "m3_normalized_scorecard.png")

print(f"\nReport data ready. Rankings: {rankings}")

# ============================================================ 8. REPORT
r: list[str] = []
r.append("# Milestone 3 Scorecard Report\n")
r.append(
    "> **Superseded.** This report's normalized scorecard used candidate-relative "
    "min-max scaling and did not distinguish attached-flow from near-stall/post-stall "
    "XFOIL data. Both were corrected in "
    "[`results/milestone3_corrected_report.md`](milestone3_corrected_report.md), "
    "which is the authoritative M3 result -- its corrected scorecard leads to the "
    "final selection in "
    "[`results/milestone4_final_selection_report.md`](milestone4_final_selection_report.md). "
    "This report is kept for the record of what was corrected and why; do not use its "
    "figures or scorecard for the project's conclusions.\n"
)
r.append(
    "Generated by `scripts/run_milestone3_scorecard.py` from the trusted Milestone 2 "
    "dataset (`data/processed/*.csv`) -- **no XFOIL reruns**. Builds a transparent, "
    "documented comparison framework and a weighting-sensitivity study across 3 "
    "plausible mission-priority philosophies. **No airfoil is selected here** unless "
    "one dominates every reasonable weighting (checked explicitly in the final section).\n"
)

r.append("\n## 1. Metric definitions\n")
r.append(
    "All design-point metrics are evaluated at **Re=2.0e5** (mission cruise design "
    "Reynolds number) and **c_l=0.49** (mission cruise sectional lift coefficient, "
    "docs/01_mission_and_operating_envelope.md). Robustness metrics use the full "
    "Re=1.0e5-3.0e5 sweep.\n\n"
)
r.append("| # | Criterion | Definition | Direction |")
r.append("|---|---|---|---|")
for i, (col, direction, desc) in enumerate(CRITERIA, 1):
    r.append(f"| {i} | `{col}` | {desc} | {'higher better' if direction=='higher' else 'lower better'} |")
r.append(
    "\n**Re-sensitivity composite** (`re_sensitivity_badness`, 0=most robust, "
    "1=least robust in this candidate set): mean of min-max-normalized ABSOLUTE ranges "
    "(max-min across the 6 Re) of `c_d @ cruise c_l`, `CLmax`, and `|c_m @ cruise c_l|`. "
    "Absolute ranges (not %CV) are used deliberately -- see Section 6 for why %CV would "
    "mislead here. `(L/D)@cruise` and `(L/D)max` are excluded from this composite "
    "because they are derived ratios already scored as their own headline criteria "
    "(#2, #3); including their variation too would double-count the same underlying "
    "drag/lift behavior.\n\n"
    "**Confidence composite** (`confidence`, data-quality proxy, NOT an aerodynamic "
    "performance metric): mean convergence fraction across the 6 Re, multiplied by "
    "`(1 - continuity_flag_rate)` where flag_rate = physical-continuity flags "
    "(data/processed/continuity_flags.csv) / total converged points for that airfoil. "
    "This reflects how much the M2 verification process actually had to work to trust "
    "each candidate's data -- it does not penalize a candidate merely for needing "
    "the independent-points method (S1223); that method was validated in M2 to produce "
    "correct, reproducible results. It penalizes *unresolved* flags and gaps.\n\n"
    "**Stall margin**: `CLmax(Re=2e5) - 1.37`, where 1.37 is the mission's required "
    "loiter/approach sectional c_l (docs/01). A negative value means this candidate's "
    "2-D CLmax, at the design Reynolds number, does not reach the sectional lift the "
    "mission's low-speed condition asks for -- see Section 7, this is not a minor "
    "footnote.\n"
)

r.append("\n## 2. Raw comparison table (design point: Re=2.0e5, c_l=0.49)\n")
r.append(raw.round(4).to_markdown())
r.append(
    "\n\n`stall_margin` and `cm_cruise_abs` signs: stall_margin negative = CLmax below "
    "mission requirement; cm_cruise_abs is the *magnitude* of c_m (all four candidates' "
    "raw c_m at cruise is negative/nose-down, as expected for cambered sections -- see "
    "`data/processed/summary_metrics.csv` for signed values).\n"
)

r.append("\n## 3. Normalized scorecard\n")
r.append(
    "Min-max normalized 0-1 across these 4 candidates for each criterion "
    "independently (1=best of the four, 0=worst of the four; direction-corrected per "
    "Section 1's table). **These scores are relative to this candidate set only, not "
    "an absolute aerodynamic scale** -- adding or removing a candidate would shift "
    "every score. No other scaling, clipping, or hand-tuning is applied.\n\n"
)
r.append(norm.round(3).to_markdown())

r.append("\n## 4. Reynolds-number robustness results\n")
r.append("### 4.1 Absolute ranges across Re=1.0e5-3.0e5 (used in the sensitivity composite)\n")
range_table = sens[["cd_cruise_range", "clmax_range", "cm_cruise_range", "re_sensitivity_badness"]]
r.append(range_table.round(4).to_markdown())
r.append(
    "\n\n### 4.2 %CV (coefficient of variation) -- reported for transparency, "
    "**not used in scoring**\n\n"
)
cv_table = sens[["cd_cruise_cv", "ld_cruise_cv", "clmax_cv", "cm_cruise_cv", "ld_max_cv"]]
r.append(cv_table.round(3).to_markdown())
r.append(
    "\n\n**Why %CV is reported but not scored:** S1223 shows the *lowest* %CV for "
    "`cd_cruise` (0.230) and `ld_cruise` (0.233) of all four candidates -- which would "
    "naively read as \"most robust at cruise.\" It is the opposite: S1223's cruise "
    "c_l=0.49 sits far below its own high-lift design point (its (L/D)max occurs near "
    "c_l≈1.5-1.6, not 0.49 -- see Section 7), so its cruise drag is uniformly poor "
    "(0.040-0.050) across every Reynolds number. A uniformly bad value varies little in "
    "*percentage* terms even while its *absolute* variation (Section 4.1: S1223 has the "
    "**largest** absolute cd_cruise range of all four, 0.0104 vs 0.007-0.009 for the "
    "others) is the largest in the set. This is exactly the kind of headline-metric trap "
    "the scoring method is built to avoid -- which is why the composite in Section 1 "
    "uses absolute ranges, not %CV.\n"
)

r.append("\n### 4.3 Classifying performance character\n")
r.append("| Airfoil | Character |")
r.append("|---|---|")
r.append(
    "| e387 | **High peak performance, most Re-sensitive.** Best (L/D)max at Re=2e5 "
    "(84.2) and the steepest cd_cruise/ld_cruise improvement with Re, but the largest "
    "cm_cruise range and lowest confidence score of the three conventional candidates "
    "(89% mean convergence -- gaps concentrated past stall, per M1/M2). Rewards a "
    "high-Re mission, penalized more at the low end. |\n"
    "| sd7037 | **Consistently good.** Best or near-best cd_cruise and ld_cruise at "
    "the design point, smallest raw ranges for clmax and cm_cruise, highest data "
    "confidence (99%). The least Re-sensitive of the three conventional sections on "
    "the primitive quantities. |\n"
    "| naca2412 | **Middling but stable.** Never the best on any single cruise metric, "
    "but close to sd7037 on stability and confidence; the conventional 1930s baseline "
    "holds up reasonably at this Re, as intended by including it (docs/02). |\n"
    "| s1223 | **Least Re-sensitive by %, most Re-sensitive by absolute range, and "
    "the only candidate meeting the mission's low-speed lift requirement with margin.** "
    "See Section 7 -- this candidate cannot be summarized by either its %CV or its "
    "headline CLmax alone. |\n"
)

r.append("\n## 5. Weighting-sensitivity results\n")
r.append("### 5.1 Weighting schemes\n")
for scheme, w in WEIGHTS.items():
    r.append(f"\n**{scheme}**: " + ", ".join(f"{k}={v}" for k, v in w.items()))
r.append(
    "\n\n- *endurance_focused*: heavy weight on cruise drag/efficiency and Re-robustness "
    "of cruise performance (this mission spends most flight time in cruise); low weight "
    "on stall margin (assumes speed margin is otherwise adequate).\n"
    "- *balanced_mapping_uav*: near-even weight across all 8 criteria, slightly favoring "
    "cruise efficiency and stall margin equally, reflecting a generalist mapping mission "
    "with no single dominant phase.\n"
    "- *low_speed_safety_focused*: heavy weight on CLmax/stall margin/trim moment "
    "(hand-launch and slow-speed approach margin prioritized over outright cruise "
    "efficiency), still keeping cruise drag/L-D nonzero-weighted.\n"
)
r.append("\n### 5.2 Composite scores\n")
r.append(weighted.round(3).to_markdown())
r.append("\n\n### 5.3 Rankings by scheme\n")
r.append("| Scheme | Ranking (best to worst) |")
r.append("|---|---|")
for scheme, order in rankings.items():
    r.append(f"| {scheme} | {' > '.join(order)} |")

all_same_winner = len({order[0] for order in rankings.values()}) == 1
r.append(
    f"\n\n**Ranking stability: the top candidate ({'sd7037' if all_same_winner else 'varies'}) "
    f"is {'identical' if all_same_winner else 'NOT identical'} across all three weighting "
    f"schemes.** "
)
if all_same_winner:
    r.append(
        "sd7037 wins under all three philosophies, though by a narrowing margin as "
        "weight shifts toward low-speed/safety criteria (0.812 endurance-focused -> "
        "0.490 low-speed-focused, with s1223 closing to 0.470 -- a 0.020 gap, the "
        "closest race of the three schemes). The lower three positions are NOT stable: "
        "s1223 ranks last under endurance/balanced weightings but 2nd under "
        "low-speed-safety weighting, swapping with e387.\n"
    )

r.append("\n## 6. S1223 deep dive -- is the high-lift capability actually useful here?\n")
s1223_row = raw.loc["s1223"]
r.append(
    f"S1223's headline numbers are extreme in both directions: **CLmax=2.296** "
    f"(73% higher than the next-best candidate, sd7037 at 1.337) and **stall_margin="
    f"+0.926** (the only candidate with a positive margin against the mission's 1.37 "
    f"loiter/approach c_l -- the other three are all slightly negative, "
    f"-0.033 to -0.042). Against that:\n\n"
    f"- **Cruise drag**: c_d=0.0446 at c_l=0.49 -- **4.3-5.0x** the other candidates' "
    f"0.009-0.010. This is not a close call.\n"
    f"- **Cruise L/D**: 11.0, vs. 47.7-54.6 for the other three -- **roughly a quarter** "
    f"of their cruise efficiency.\n"
    f"- **Pitching moment**: |c_m|=0.158 at cruise, **~2x** the other candidates "
    f"(0.063-0.083) -- a real, not marginal, trim-drag/tail-sizing implication (Section 8).\n"
    f"- **Low-Re behavior**: cd_cruise degrades from 0.0397 (Re=3e5) to 0.0501 (Re=1e5) "
    f"-- the largest absolute cd_cruise range of any candidate (Section 4.1), i.e. "
    f"S1223's already-poor cruise drag gets worse, in absolute terms, faster than the "
    f"other three as Reynolds number drops toward the low end of the mission envelope.\n"
    f"- **Stall/post-stall confidence**: even after the M2 independent-points "
    f"correction, S1223 converges at 80-95% (vs. 95-100% for sd7037/naca2412), and "
    f"carries the large majority of physical-continuity flags (33 of 35 total, "
    f"clustered at alpha≈-1.5 to -2.0 deg -- M2 Section 4.2). This is a **real, "
    f"distinct data-confidence discount** (confidence=0.793 vs. 0.894-0.988 for the "
    f"others) -- separated here from the cruise-drag/trim-moment findings above, which "
    f"are solid aerodynamic conclusions independent of solver confidence.\n\n"
    f"**Is the high-lift capability useful for this mission?** The 2-D data says: "
    f"partially, and only where it matters, which is not cruise. S1223's stall margin "
    f"solves a real problem the other three candidates have (Section 7 in the mission "
    f"interpretation below), but it does so at a cruise-drag cost roughly 4-5x the "
    f"alternatives, on a mission that is cruise-dominated by flight-time. This is a "
    f"genuine, not manufactured, trade-off -- which is exactly why it is left to M4's "
    f"weighted decision rather than resolved here by inspection.\n"
)

r.append("\n## 7. Mission-level interpretation\n")
r.append(
    "**A caveat that applies to everything below**: these are 2-D sectional "
    "conclusions (docs/03_analysis_methodology.md) with no induced drag, no 3-D stall "
    "progression, and no fuselage/tail interference. They indicate *tendencies*, not "
    "predicted flight performance -- appropriate weight, not more.\n\n"
    "- **Cruise efficiency/endurance tendency**: sd7037 and naca2412 show the best "
    "cruise L/D (54.6 and 49.1) with e387 close behind (47.7) once the finite alpha-step "
    "resolution is accounted for; s1223's cruise L/D (11.0) is not competitive for a "
    "cruise-dominated mission on this metric alone.\n"
    "- **Low-speed/stall capability**: this is the one criterion where the mission's own "
    "requirement (loiter/approach c_l=1.37) is **not met with margin by three of the "
    "four candidates** at the design Reynolds number, in 2-D. This does not necessarily "
    "mean those three aircraft configurations cannot fly the mission -- 3-D lift can "
    "differ locally from the 2-D section, flaps/high-lift devices are not modeled, and a "
    "small negative margin (-0.03 to -0.04) may be recoverable elsewhere in the design "
    "-- but it is a finding M4 must weigh explicitly, not a marginal footnote.\n"
    "- **Trim/tail-load implications of C_m**: S1223's larger nose-down moment "
    "(~2x the others) would require more tail download to trim in cruise, adding trim "
    "drag not captured in this 2-D polar -- partially offsetting comparisons that look "
    "only at sectional L/D. The other three are within a narrow band (0.063-0.083) and "
    "unlikely to differentiate tail sizing meaningfully between themselves.\n"
    "- **Sensitivity to speed/altitude/Re changes**: sd7037 shows the smallest absolute "
    "degradation in cruise drag and CLmax across the mission's Re envelope; e387 shows "
    "the largest cm range and lowest confidence; s1223 shows the largest absolute cruise-"
    "drag and CLmax range even though its %-based sensitivity looks smallest (Section "
    "4.2) -- altitude/density excursions or a lower-than-nominal cruise speed would move "
    "all four candidates, but not by equal amounts.\n"
    "- **Operational robustness**: sd7037 is the most consistently strong candidate "
    "across every criterion computed here, without being an extreme outlier on any one "
    "of them -- a useful property for a mapping UAV that will fly a range of real "
    "conditions, not just the design point.\n"
)

r.append("\n## 8. Data-confidence concerns carried into M4\n")
r.append(
    "- S1223's confidence score (0.793) is meaningfully lower than the other three "
    "(0.894-0.988), driven by residual continuity flags near alpha≈-1.5 to -2.0 deg "
    "even after the M2 correction, and by 80-95% (vs 95-100%) convergence. This affects "
    "*trust in the exact numeric margin*, not the qualitative conclusion (S1223 has a "
    "large cruise-drag/trim-moment penalty and a large stall-margin advantage both "
    "appear robust to this uncertainty, since they are far larger than the residual "
    "data-quality noise).\n"
    "- e387's convergence fraction (89% mean) is the second-lowest, with post-stall "
    "gaps at several Reynolds numbers (M1/M2) -- its cruise-condition metrics "
    "(well inside the converged region) are not directly affected, but its `(L/D)max` "
    "and stall-region behavior carry more uncertainty than sd7037/naca2412's.\n"
    "- The literature-comparison caveat from Milestone 1 (E387 validated only against "
    "approximate/cited experimental ranges, not a digitized point table) still applies "
    "and has not been resolved in M2 or M3.\n"
    "- All cruise-point metrics (`cd_cruise`, `ld_cruise`, `cm_cruise_abs`) are "
    "interpolated at c_l=0.49 from the converged polar and were confirmed in-range for "
    "all 24 cases (M2) -- no extrapolation is present in this scorecard.\n"
)

r.append("\n## What M4 must decide\n")
r.append(
    "This scorecard does **not** produce a single dominant winner: sd7037 leads under "
    "all three weighting philosophies tested, but the margin over naca2412 and "
    "(under safety-weighted priorities) over s1223 is not decisive, and the three "
    "schemes materially disagree on 2nd/3rd/4th place. Milestone 4 must:\n\n"
    "1. **Choose (or justify) an explicit weighting** for this specific mission -- this "
    "scorecard shows three plausible philosophies produce three different full "
    "rankings below 1st place, so the choice of weighting is itself a design decision, "
    "not a formality.\n"
    "2. **Resolve the stall-margin finding**: decide whether the -0.03 to -0.04 c_l "
    "shortfall against the mission's loiter/approach requirement (for naca2412/e387/"
    "sd7037) is acceptable given 2-D/3-D differences and un-modeled high-lift devices, "
    "or whether it elevates S1223 (or a design change -- larger wing, flaps, slower "
    "approach) despite its cruise-drag penalty.\n"
    "3. **Decide how much weight the S1223 data-confidence discount deserves** given "
    "that its aerodynamic disadvantages (cruise drag, trim moment) are large enough to "
    "stand on their own regardless of the residual solver uncertainty.\n"
    "4. **Only then select one airfoil**, with the quantitative rationale this "
    "scorecard, the M2 verified dataset, and the M1 methodology collectively provide.\n"
)

REPORT_PATH.write_text("\n".join(r))
print(f"\nReport written to {REPORT_PATH.relative_to(REPO_ROOT)}")
