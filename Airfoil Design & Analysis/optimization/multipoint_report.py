"""Compare the selected section with the reference at each prescribed lift."""

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import MaxNLocator, PercentFormatter

from geometry_generator.cst import CSTDesign

SWEEPS = [("", "200 panels, 0.25°", "#29456B"), ("refined_", "240 panels, 0.1°", "#C54D18")]


def _pairs(baseline, winner):
    rows = []
    for ref, best in zip(baseline["points"], winner["points"], strict=True):
        if ref["cl"] != best["cl"]:
            raise ValueError("The reference and selected section must have matching lift targets")
        row = {"cl": ref["cl"], "baseline": baseline["name"], "winner": winner["name"]}
        ratios = []
        for prefix, _, _ in SWEEPS:
            for field in ("cd", "cm", "alpha"):
                key = prefix + field
                row["baseline_" + key] = ref[key]
                row["winner_" + key] = best[key]
            ratio = best[prefix + "cd"] / ref[prefix + "cd"]
            ratios.append(ratio)
            row[prefix + "reduction_pct"] = 100 * (1 - ratio)
        row["worst_ratio"] = max(ratios)
        rows.append(row)
    return pd.DataFrame(rows)


def _table(points, prefix, label):
    base = points["baseline_" + prefix + "cd"].mean()
    best = points["winner_" + prefix + "cd"].mean()
    lines = [
        "",
        f"### {label} angle spacing",
        "",
        f"Arithmetic mean Cd changed from {base:.6f} to {best:.6f} ({best / base - 1:+.2%}).",
        "",
        "| Cl | Reference Cd | Selected Cd | Drag reduction | Reference Cm | Selected Cm |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for row in points.to_dict("records"):
        ref, selected = "baseline_" + prefix, "winner_" + prefix
        lines.append(
            f"| {row['cl']:g} | {row[ref + 'cd']:.6f} | {row[selected + 'cd']:.6f} | "
            f"{row[prefix + 'reduction_pct']:+.2f}% | {row[ref + 'cm']:.5f} | {row[selected + 'cm']:.5f} |"
        )
    return lines


def write_report(out, summary, history):
    cfg = summary["config"]
    baseline, winner = summary["baseline"], summary["winner"]
    conditions = f"Re = {cfg['reynolds']:,}  ·  Mach {cfg['mach']:g}  ·  |Cm| ≤ {cfg['max_abs_cm']:g}"
    lines = ["## Multipoint airfoil optimization", "", conditions, ""]
    if winner is None:
        lines.append(f"**No section selected.** {summary['status']}")
    else:
        points = _pairs(baseline, winner)
        points.to_csv(out / "points.csv", index=False)
        if winner["origin"] == "baseline":
            lines.append(f"**{summary['status']}**")
        else:
            improved = int((points.worst_ratio < 1).sum())
            lines.append(
                f"**{winner['name']} vs {baseline['name']}.** The selected section reduced drag "
                f"at {improved} of {len(points)} lift targets on both sweeps."
            )
        lines += [
            "",
            (
                f"**Verified score {winner['score']:.6f}** (reference 1.0). At each lift target, "
                "the calculation uses the larger of the two drag ratios relative to the reference. "
                "The score averages the mean and the highest of these ratios. Lower is better."
            ),
            "",
            "Positive reductions mean less drag. Negative reductions mean more drag.",
        ]
        for prefix, label, _ in SWEEPS:
            lines += _table(points, prefix, label)
        _plot(out, conditions, baseline, winner, points, history)
    if summary["evolution"]:
        de, counts = summary["evolution"], summary["counts"]
        lines += [
            "",
            f"The 160-panel search ran for {de['generations']} generations. "
            f"Of {de['evaluations']} evaluations, {counts['feasible']} were feasible and "
            f"{counts['errors']} had solver errors. "
            + (
                "The search converged." if de["converged"] else "The search stopped before convergence."
            ),
        ]
    lines += ["", "These XFOIL estimates apply to two-dimensional sections at the stated conditions."]
    (out / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _plot(out, conditions, baseline, winner, points, history):
    fig = plt.figure(figsize=(11.5, 7.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(0.9, 1.35))
    shape = fig.add_subplot(grid[0, :])
    drag, progress = fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])
    fig.suptitle(f"Multipoint section comparison     /     {conditions}", weight="bold", fontsize=14)
    sections = [baseline] if winner["origin"] == "baseline" else [baseline, winner]
    for row, color, style in zip(sections, ("#29456B", "#C54D18"), ("--", "-")):
        af = CSTDesign(row["name"], **row["cst"]).geometry()
        shape.plot(af.xu, af.yu, style, color=color, label=af.name, linewidth=2)
        shape.plot(af.xl, af.yl, style, color=color, linewidth=2)
    shape.set(xlabel="x / chord", ylabel="y / chord", aspect="equal")
    shape.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2, frameon=False)

    drag.axhline(0, color="#64748B", linewidth=1)
    for (prefix, label, color), marker in zip(SWEEPS, ("o--", "s-")):
        drag.plot(points.cl, points[prefix + "reduction_pct"], marker, color=color, label=label)
    drag.set(
        title=f"Drag reduction relative to {baseline['name']}",
        xlabel="Lift coefficient",
        ylabel="Reduction in section drag",
        xticks=points.cl,
    )
    drag.yaxis.set_major_formatter(PercentFormatter(100))

    progress.axhline(1, color="#64748B", linestyle=":", label="Reference")
    search = history[(history.stage == "multipoint") & history.feasible]
    if not search.empty:
        minima = search.groupby("generation").score.min()
        progress.scatter(minima.index, minima, s=24, color="#29456B", label="Generation minimum")
        progress.step(minima.index, minima.cummin(), where="post", color="#13796E", label="Best so far")
    progress.set(title="Search before verification", xlabel="Generation", ylabel="Screening score")
    progress.xaxis.set_major_locator(MaxNLocator(integer=True))
    progress.ticklabel_format(axis="y", useOffset=False)
    for ax in (drag, progress):
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.18),
            ncol=3,
            frameon=False,
            fontsize=9,
            columnspacing=1,
        )
    for ax in (shape, drag, progress):
        ax.grid(alpha=0.16)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(out / "comparison.png", dpi=160)
    fig.savefig(out / "comparison.pdf")
    plt.close(fig)
