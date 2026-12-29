"""Compare the selected section with the reference at each prescribed lift."""

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator, PercentFormatter

from geometry_generator.cst import CSTDesign

SWEEPS = [("", "200 panels, 0.25°", "#29456B"), ("refined_", "240 panels, 0.1°", "#C54D18")]


def _pairs(baseline, winner):
    rows = []
    for ref, best in zip(baseline["points"], winner["points"], strict=True):
        if ref["cl"] != best["cl"] or ref.get("reynolds") != best.get("reynolds"):
            raise ValueError("The reference and comparison section must have matching conditions")
        row = {"cl": ref["cl"], "baseline": baseline["name"], "winner": winner["name"]}
        if "reynolds" in ref:
            row = {"reynolds": ref["reynolds"], **row}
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


def _robust_report(out, summary, history, conditions):
    ref, winner = summary["baseline"], summary["winner"]
    retained = winner["origin"] == "baseline"
    points = _pairs(ref, winner)
    cells = pd.MultiIndex.from_product([summary["reynolds_grid"], summary["targets"]])
    if not points.set_index(["reynolds", "cl"]).index.equals(cells):
        raise ValueError("Expected every Reynolds number and lift target in grid order")
    points.to_csv(out / "points.csv", index=False)
    compared = winner
    if retained:
        compared = min(summary["verified_finalists"], key=lambda row: row["score"])
        points = _pairs(ref, compared)
        points.rename(columns=lambda key: key.replace("winner", "challenger")).to_csv(
            out / "challenger_points.csv", index=False
        )
    label = "Challenger" if retained else "Selected section"
    wins = int((points.worst_ratio < 1).sum())
    worst = points.loc[points.worst_ratio.idxmax()]
    lines = [
        (
            f"**{'Retain' if retained else 'Select'} {winner['name']}.** "
            f"{label} {compared['name']} scored {compared['score']:.6f} against {ref['name']} (1.0)."
        ),
        "",
        (
            f"{compared['name']} reduced drag on both sweeps at **{wins} of {len(points)}** conditions. "
            f"The mean relative change was {points.worst_ratio.mean() - 1:+.2%}. "
            f"The worst change was {worst.worst_ratio - 1:+.2%} at Re = {worst.reynolds:,} "
            f"and Cl = {worst.cl:g}."
        ),
        "",
        (
            "Each condition uses the larger drag ratio from the two sweeps. The score averages "
            "the mean and maximum of these ratios. Lower is better."
        ),
        "",
        (
            f"| Sweep | Mean Cd, {ref['name']} | Mean Cd, {compared['name']} | Mean Cd change | "
            "Worst change | Wins | Peak absolute Cm |"
        ),
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for prefix, sweep, _ in SWEEPS:
        base = points["baseline_" + prefix + "cd"].mean()
        best = points["winner_" + prefix + "cd"].mean()
        reduction = points[prefix + "reduction_pct"]
        peak = points["winner_" + prefix + "cm"].abs().max()
        lines.append(
            f"| {sweep} | {base:.6f} | {best:.6f} | {best / base - 1:+.2%} | "
            f"{-reduction.min():+.2f}% | {(reduction > 0).sum()}/{len(points)} | {peak:.5f} |"
        )
    cfg = summary["config"]
    lines += [
        "",
        (
            f"{compared['name']} has {compared['t']:.3%} thickness "
            f"(allowed {cfg['t_min']:.1%} to {cfg['t_max']:.1%}). "
            f"See `{'challenger_points' if retained else 'points'}.csv` for all paired values."
        ),
    ]
    _plot(out, conditions, ref, compared, points, history, retained=retained)
    return lines


def _holdout_report(out, holdout):
    ref, candidate = holdout["baseline"], holdout["candidate"]
    if candidate == ref:
        raise ValueError("Holdout checks require a distinct candidate")
    pd.DataFrame(holdout["rows"]).to_csv(out / "holdout.csv", index=False)
    counts = holdout["counts"]
    return [
        "",
        f"### Holdout checks for {candidate} vs {ref}",
        "",
        (
            f"Direct lift solves with {holdout['panels']} panels produced paired results at "
            f"{counts['compared']} of {counts['total']} additional conditions. "
            "These checks took place after selection and did not affect the ranking."
        ),
        "",
        f"| Lower drag for {candidate} | Lower drag for {ref} | Ties | Missing pairs |",
        "|---:|---:|---:|---:|",
        f"| {counts['candidate_wins']} | {counts['baseline_wins']} | {counts['ties']} | {counts['missing']} |",
        "",
        "See `holdout.csv` for drag, pitching moment and reasons for missing pairs.",
    ]


def write_report(out, summary, history):
    cfg = summary["config"]
    baseline, winner = summary["baseline"], summary["winner"]
    conditions = f"Re = {cfg['reynolds']:,}  ·  Mach {cfg['mach']:g}  ·  |Cm| ≤ {cfg['max_abs_cm']:g}"
    lines = ["## Multipoint airfoil optimization", "", conditions, ""]
    robust = cfg["mode"] in {"robust", "refine"}
    if robust:
        grid = " / ".join(f"{re:,}" for re in summary["reynolds_grid"])
        conditions = f"Re = {grid}  ·  Mach {cfg['mach']:g}  ·  |Cm| ≤ {cfg['max_abs_cm']:g}"
        title = (
            f"Refine {baseline['name']}" if cfg["mode"] == "refine" else "Robust airfoil optimization"
        )
        lines = [f"## {title}", "", conditions, ""]
    if winner is None:
        lines.append(f"**No section selected.** {summary['status']}")
    elif robust:
        lines += _robust_report(out, summary, history, conditions)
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
        unit = "generation" if de["generations"] == 1 else "generations"
        lines += [
            "",
            f"The 160-panel search ran for {de['generations']} {unit}. "
            f"Of {de['evaluations']} evaluations, {counts['feasible']} were feasible and "
            f"{counts['errors']} had solver errors. "
            + (
                "The search converged." if de["converged"] else "The search stopped before convergence."
            ),
        ]
    if winner and summary.get("holdout"):
        lines += _holdout_report(out, summary["holdout"])
    lines += ["", "These XFOIL estimates apply to two-dimensional sections at the stated conditions."]
    (out / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _heatmap(ax, points, reference):
    table = points.pivot(index="reynolds", columns="cl", values="refined_reduction_pct")
    limit = max(table.abs().max().max(), 1e-9)
    colors = LinearSegmentedColormap.from_list("reduction", ["#A73815", "#F8F8F5", "#006859"])
    ax.imshow(table, cmap=colors, vmin=-limit, vmax=limit, aspect="auto")
    ax.set_xticks(range(len(table.columns)), [f"{cl:g}" for cl in table.columns])
    ax.set_yticks(range(len(table)), [f"{re:,}" for re in table.index])
    for i, row in enumerate(table.values):
        for j, value in enumerate(row):
            ax.text(
                j,
                i,
                f"{value:+.2f}%",
                ha="center",
                va="center",
                weight="bold",
                color="white" if abs(value) > 0.75 * limit else "#091220",
            )
    ax.set(
        title=f"Drag reduction vs {reference} · 240 panels",
        xlabel="Lift coefficient",
        ylabel="Reynolds number",
    )
    ax.text(
        0.5, -0.2, "Positive values mean less drag", transform=ax.transAxes, ha="center", fontsize=9
    )


def _plot(out, conditions, baseline, winner, points, history, retained=False):
    fig = plt.figure(figsize=(11.5, 7.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(0.9, 1.35))
    shape = fig.add_subplot(grid[0, :])
    drag, progress = fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])
    robust = "reynolds" in points and points.reynolds.nunique() > 1
    title = "Multipoint section comparison"
    if robust:
        title = f"Retain {baseline['name']}" if retained else f"Select {winner['name']}"
    fig.suptitle(f"{title}     /     {conditions}", weight="bold", fontsize=14)
    sections = [baseline] if winner["origin"] == "baseline" else [baseline, winner]
    for row, color, style in zip(sections, ("#29456B", "#C54D18"), ("--", "-")):
        af = CSTDesign(row["name"], **row["cst"]).geometry()
        label = f"Challenger {af.name}" if retained and row is winner else af.name
        shape.plot(af.xu, af.yu, style, color=color, label=label, linewidth=2)
        shape.plot(af.xl, af.yl, style, color=color, linewidth=2)
    shape.set(xlabel="x / chord", ylabel="y / chord", aspect="equal")
    shape.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2, frameon=False)

    if robust:
        _heatmap(drag, points, baseline["name"])
    else:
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
    search = history[history.stage.isin(["multipoint", "robust", "refine"]) & history.feasible]
    if not search.empty:
        minima = search.groupby("generation").score.min()
        progress.scatter(minima.index, minima, s=24, color="#29456B", label="Generation minimum")
        progress.step(minima.index, minima.cummin(), where="post", color="#13796E", label="Best so far")
    progress.set(title="Search before verification", xlabel="Generation", ylabel="Screening score")
    progress.xaxis.set_major_locator(MaxNLocator(integer=True))
    progress.ticklabel_format(axis="y", useOffset=False)
    for ax in [progress] if robust else [drag, progress]:
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.18),
            ncol=3,
            frameon=False,
            fontsize=9,
            columnspacing=1,
        )
    for ax in [shape, progress] if robust else [shape, drag, progress]:
        ax.grid(alpha=0.16)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(out / "comparison.png", dpi=160)
    fig.savefig(out / "comparison.pdf")
    plt.close(fig)
