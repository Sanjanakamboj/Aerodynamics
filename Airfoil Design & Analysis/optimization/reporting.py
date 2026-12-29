"""Portable outputs for both the local run and the Actions artifact."""

import json

import matplotlib.pyplot as plt

from geometry_generator import generate_parametric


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

    def number(x, digits):
        return "—" if x is None else f"{x:.{digits}f}"

    for i, row in enumerate([result["baseline"], *result["verified_finalists"]]):
        label = "Reference" if i == 0 else f"#{i}"
        lines.append(
            f"| {label} · {row['name']} | {row['m']:.3%} | {row['p']:.2%} | {row['t']:.3%} | "
            f"{number(row['alpha'], 3)} | {number(row.get('screening_cd'), 6)} | "
            f"{number(row['cd'], 6)} | {number(row['cm'], 5)} | "
            f"{row['reason'] or 'Feasible'} |"
        )
    lines.append("")
    if not result["winner"]:
        lines.append("**No candidate passed verification.** See history.csv for rejection reasons.")
    elif result["winner"]["origin"] == "baseline":
        lines.append("**Retain the reference.** No verified candidate reduced its drag.")
    elif result["drag_reduction_pct"] is None:
        lines.append("No drag comparison is available at the requested lift for the reference.")
    else:
        change = -result["drag_reduction_pct"]
        lines.append(
            f"**Section drag changed by {change:+.2f}% relative to the reference at equal lift.**"
        )
    top = result["verified_finalists"][:2]
    if len(top) == 2 and top[1]["cd"] - top[0]["cd"] < 1e-5:
        lines += [
            "",
            (
                "The two lowest drag estimates differ by less than one XFOIL output increment "
                "(0.00001). Treat them as tied."
            ),
        ]
    counts = result["counts"]
    lines += [
        "",
        (
            f"Feasible grid evaluations: {counts['feasible_grid']}. "
            f"Feasible DE evaluations: {counts['feasible_de']}. Solver errors: {counts['errors']}."
        ),
    ]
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
    lines += [
        "",
        (
            "Ranking uses XFOIL at 200 panels and 0.25° spacing. "
            "These are two-dimensional section predictions at one operating point."
        ),
    ]
    return "\n".join(lines) + "\n"


def write_results(out, summary, history, polars, baseline):
    history.to_csv(out / "history.csv", index=False)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    (out / "summary.md").write_text(_summary(summary), encoding="utf-8")
    baseline.geometry().export_dat(out / "baseline.dat")
    reference = polars.get(baseline[:3])
    if reference is not None:
        reference.to_csv(out / "baseline_polar.csv", index=False)
    winner = summary["winner"]
    if winner is None:
        return
    best = generate_parametric(winner["m"], winner["p"], winner["t"], name=winner["name"])
    best.export_dat(out / "best.dat")
    polar = polars[(winner["m"], winner["p"], winner["t"])]
    polar.to_csv(out / "best_polar.csv", index=False)
    _plot(out, summary, history, baseline.geometry(), best, reference, polar)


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
    search = history[history.stage.isin(["grid", "de"])].reset_index(drop=True)
    for color, (stage, group) in zip(colors, search.groupby("stage", sort=False)):
        valid = group[group.feasible]
        progress.scatter(valid.index + 1, valid.cd, s=12, alpha=0.65, color=color, label=stage.upper())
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
