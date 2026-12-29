"""Portable outputs for both the local run and the Actions artifact."""

import json

import matplotlib.pyplot as plt


def _summary(result):
    cfg = result["config"]
    lines = [
        "## Airfoil optimization",
        "",
        (
            f"Re = {cfg['reynolds']:,} · Mach = {cfg['mach']:g} · Target Cl = {cfg['target_cl']:g} · "
            f"Maximum |Cm| = {cfg['max_abs_cm']:g}"
        ),
        "",
        "| Section | Camber | Location | Thickness | α (deg) | Coarse Cd | Verified Cd | Cm | Result |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    cst = cfg["mode"] == "cst"
    if cst:
        lines[-2] = (
            "| Section | Camber | Location | Thickness | α (deg) | Cd 160 | Cd 200 | Cd 240 | Cm 200 | Cm 240 |"
        )
        lines[-1] = "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"

    def number(x, digits):
        return "—" if x is None else f"{x:.{digits}f}"

    for i, row in enumerate([result["baseline"], *result["verified_finalists"]]):
        label = "Reference" if i == 0 else f"#{i}"
        prefix = (
            f"| {label} · {row['name']} | {row['m']:.3%} | {row['p']:.2%} | {row['t']:.3%} | "
            f"{number(row['alpha'], 3)} | {number(row.get('screening_cd'), 6)} | "
            f"{number(row['cd'], 6)} | "
        )
        if cst:
            lines.append(
                prefix + f"{number(row['refined_cd'], 6)} | {number(row['cm'], 5)} | "
                f"{number(row['refined_cm'], 5)} |"
            )
        else:
            lines.append(prefix + f"{number(row['cm'], 5)} | {row['reason'] or 'Feasible'} |")
    lines.append("")
    if not result["winner"]:
        lines.append("**No candidate passed verification.** See history.csv for rejection reasons.")
    elif result["winner"]["origin"] == "baseline":
        lines.append("**Retain the reference.** No verified candidate improved the ranking score.")
    elif result["drag_reduction_pct"] is None:
        lines.append("No drag comparison is available at the requested lift for the reference.")
    elif cst:
        changes = [-result[k] for k in ("drag_reduction_pct", "refined_drag_reduction_pct")]
        lines.append(
            f"**{result['winner']['name']} vs DE 216** at equal lift. "
            f"Drag changed by {changes[0]:+.2f}% at 200 panels and {changes[1]:+.2f}% at 240 panels."
        )
    else:
        change = -result["drag_reduction_pct"]
        lines.append(
            f"**Section drag changed by {change:+.2f}% relative to the reference at equal lift.**"
        )
    top = result["verified_finalists"][:2]
    scores = [max(r["cd"], r["refined_cd"]) if cst else r["cd"] for r in top]
    if len(scores) == 2 and abs(scores[1] - scores[0]) < 1e-5:
        lines += [
            "",
            (
                "The two lowest drag estimates differ by less than one XFOIL output increment "
                "(0.00001). Treat them as tied."
            ),
        ]
    counts = result["counts"]
    lines.append("")
    if cst:
        lines.append(
            f"The CST search had {counts['feasible_cst']} feasible evaluations and "
            f"{counts['errors']} solver errors."
        )
    else:
        lines.append(
            f"Feasible grid evaluations: {counts['feasible_grid']}. "
            f"Feasible DE evaluations: {counts['feasible_de']}. Solver errors: {counts['errors']}."
        )
    if result["evolution"]:
        de = result["evolution"]
        unit = "generation" if de["generations"] == 1 else "generations"
        lines.append(
            f"DE ran {de['generations']} {unit} and {de['evaluations']} evaluations. "
            + (
                "It met the stopping tolerance."
                if de["converged"]
                else "It reached the generation limit before convergence."
            )
        )
    if cst:
        lines += [
            "",
            (
                "Ranking uses the higher drag from two XFOIL sweeps, "
                "200 panels at 0.25° and 240 panels at 0.1°. The 160-panel column uses a direct lift solve. "
                "The reference uses the original NACA parameters. CST values use the vertical gap and mean line. "
                "These estimates apply to one 2D operating point."
            ),
        ]
        return "\n".join(lines) + "\n"
    lines += [
        "",
        (
            "Ranking uses XFOIL at 200 panels and 0.25° spacing. "
            "These are two-dimensional section predictions at one operating point."
        ),
    ]
    return "\n".join(lines) + "\n"


def write_results(out, summary, history, baseline, reference, best, polar):
    history.to_csv(out / "history.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    (out / "summary.md").write_text(_summary(summary), encoding="utf-8")
    baseline.export_dat(out / "baseline.dat")
    if reference is not None:
        reference.to_csv(out / "baseline_polar.csv", index=False)
    if best is None:
        return
    best.export_dat(out / "best.dat")
    polar.to_csv(out / "best_polar.csv", index=False)
    _plot(out, summary, history, baseline, best, reference, polar)


def _plot(out, result, history, baseline, best, ref_df, best_df):
    cfg = result["config"]
    fig = plt.figure(figsize=(11, 7.5), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[0.9, 1.2])
    shape = fig.add_subplot(grid[0, :])
    polar = fig.add_subplot(grid[1, 0])
    progress = fig.add_subplot(grid[1, 1])
    fig.suptitle(
        f"Section drag at Cl = {cfg['target_cl']:g}    /    Re = {cfg['reynolds']:,}    /    "
        f"Mach {cfg['mach']:g}",
        fontweight="bold",
        fontsize=15,
    )
    colors = ["#29456B", "#C54D18"]
    for section, df, row, color, style in [
        (baseline, ref_df, result["baseline"], colors[0], "--"),
        (best, best_df, result["winner"], colors[1], "-"),
    ]:
        shape.plot(section.xu, section.yu, style, color=color, label=section.name)
        shape.plot(section.xl, section.yl, style, color=color)
        if df is not None:
            polar.plot(df.CD, df.CL, style, color=color, label=section.name)
            if row["cd"] is not None:
                polar.scatter(row["cd"], cfg["target_cl"], color=color, zorder=5)
    shape.set(xlabel="x / chord", ylabel="y / chord", aspect="equal")
    shape.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.24), frameon=False)
    polar.axhline(cfg["target_cl"], color="#64748B", linestyle=":", linewidth=1)
    polar.set(xlabel="Drag coefficient", ylabel="Lift coefficient", title="Verification polars")
    search = history[history.stage.isin(["grid", "de", "cst"])].reset_index(drop=True)
    for color, (stage, group) in zip(colors, search.groupby("stage", sort=False)):
        valid = group[group.feasible]
        progress.scatter(
            valid.index + 1, valid.cd, s=12, alpha=0.65, color=color, label=stage.upper()
        )
    progress.step(
        search.index + 1,
        search.cd.where(search.feasible).cummin().ffill(),
        where="post",
        color="#13796E",
        label="Coarse minimum",
    )
    progress.set(
        xlabel="Evaluation", ylabel="Drag coefficient", title="Coarse search before verification"
    )
    progress.legend(frameon=False)
    for ax in (shape, polar, progress):
        ax.grid(alpha=0.16)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(out / "comparison.png", dpi=150)
    fig.savefig(out / "comparison.pdf")
    plt.close(fig)
