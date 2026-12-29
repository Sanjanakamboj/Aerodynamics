"""Summarize matched RC 596 lift targets separately from the SU2 angle sweeps."""

from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

# Primary comparison first, followed by mesh and transition sensitivity.
_SERIES = {
    ("sst", "standard"): ("SST standard", "#006eab", "s-"),
    ("sst", "fine"): ("SST fine", "#c95912", "D--"),
    ("lm", "standard"): ("SST + LM standard", "#008469", "^-."),
}


def _number(value, fmt):
    return format(value, fmt) if pd.notna(value) and np.isfinite(value) else "—"


def _plot(reference, matched):
    panels = reference.sort_values("cl").groupby("reynolds")
    fig = Figure(figsize=(max(6, 4.3 * len(panels)), 4.8))
    axes = fig.subplots(1, len(panels), sharey=True, squeeze=False)[0]
    handles = {}
    for ax, (re, ref) in zip(axes, panels, strict=True):
        (handles["XFOIL"],) = ax.plot(ref.cl, ref.cd, "o-", color="#263549", lw=2)
        for (model, mesh), (label, color, style) in _SERIES.items():
            rows = matched.loc[
                (matched.model == model)
                & (matched.mesh == mesh)
                & (matched.reynolds == re)
            ]
            if not rows.status.eq("ok").any():
                continue
            # Keep gaps at failed or absent targets, including failed interior samples.
            drag = rows[rows.status == "ok"].set_index("cl").cfd_cd.reindex(ref.cl)
            (handles[label],) = ax.plot(ref.cl, drag, style, color=color, lw=1.8, ms=5)
        ax.set(title=f"Re = {re:,}", xlabel="Lift coefficient  $C_L$", xticks=ref.cl)
        ax.grid(color="#dee4eb", lw=0.75)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Drag coefficient  $C_D$")
    fig.suptitle("RC 596   /   Drag at matched lift", fontsize=15, weight="bold")
    columns = 2 if len(panels) == 1 else 4
    fig.legend(
        handles.values(),
        handles.keys(),
        loc="lower center",
        ncols=columns,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0.12, 1, 0.99))
    return fig


def _grid_check(matched):
    sst = matched[matched.model == "sst"]
    if not sst.mesh.eq("fine").any():
        return []
    lines = [
        "## SST mesh sensitivity",
        "",
        (
            "Each difference uses fine minus standard at the same lift. "
            "Two meshes alone cannot establish grid convergence."
        ),
        "",
        "| Re | Paired targets | Mean ΔCd | Largest absolute ΔCd | Largest relative change |",
        "|---:|---:|---:|---:|---:|",
    ]
    for re, rows in sst.groupby("reynolds"):
        planned = rows[rows.mesh == "fine"]
        if planned.empty:
            continue
        paired = rows[rows.status == "ok"].pivot(
            index="cl", columns="mesh", values="cfd_cd"
        )
        paired = paired.reindex(columns=["standard", "fine"]).dropna()
        delta = paired.fine - paired.standard
        lines.append(
            f"| {re:,} | {len(delta)}/{len(planned)} | {_number(delta.mean(), '+.6f')} "
            f"| {_number(delta.abs().max(), '.6f')} "
            f"| {_number((delta.abs() / paired.standard).max(), '.2%')} |"
        )
    return [*lines, ""]


def write_report(
    out: Path, polars: pd.DataFrame, reference: pd.DataFrame, matched: pd.DataFrame
):
    """Write the Actions summary and drag comparison using only accepted lift matches."""
    out.mkdir(parents=True, exist_ok=True)
    main = matched[(matched.model == "sst") & (matched.mesh == "standard")]
    failures = polars[~polars.converged.eq(True)]
    retries = int(polars["attempts"].eq(2).sum()) if "attempts" in polars else 0
    lines = [
        "# RC 596 drag at matched lift",
        "",
        (
            f"Standard SST matched **{main.status.eq('ok').sum()}/{len(main)}** lift targets. "
            f"Across all sweeps, **{len(failures)}/{len(polars)}** SU2 angle cases "
            f"lacked a converged result. {retries} cases needed a second attempt with "
            "a lower maximum CFL and the same convergence criteria."
        ),
        "",
        (
            "SU2 solves steady 2D incompressible RANS with 0.1% inlet turbulence intensity "
            "and a turbulent to molecular viscosity ratio of 10. SST assumes fully turbulent flow. "
            "SST + LM adds Langtry–Menter transition. XFOIL uses Mach 0.044 and Ncrit 9. "
            "These transition assumptions differ, so this comparison cannot establish experimental accuracy."
        ),
        "",
        "## Coverage and mean differences",
        "",
        (
            "Means include matched targets only. Percentages use XFOIL drag at each target. "
            "The maximum y+ uses available wall data across the angle sweep."
        ),
        "",
        "| Model and mesh | Re | Matched | Failed angles | Max y+ | Mean ΔCd | Mean ΔCd % |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    details = [
        "## Results by lift target",
        "",
        (
            "Differences use SU2 minus XFOIL. Quarter-chord Cm is positive nose up. "
            "Only exact matches or interpolation between adjacent converged angles are used."
        ),
        "",
        (
            "| Model and mesh | Re | Cl | XFOIL Cd | SU2 Cd | ΔCd | ΔCd % "
            "| α (°) XFOIL / SU2 (Δ) | Cm XFOIL / SU2 (Δ) | Status |"
        ),
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for (model, mesh), (label, _, _) in _SERIES.items():
        cases = polars[(polars.model == model) & (polars.mesh == mesh)]
        series = matched[(matched.model == model) & (matched.mesh == mesh)]
        for re, rows in series.sort_values("cl").groupby("reynolds"):
            run = cases[cases.reynolds == re]
            ok = rows[rows.status == "ok"]
            lines.append(
                f"| {label} | {re:,} | {len(ok)}/{len(rows)} "
                f"| {len(run) - run.converged.eq(True).sum()}/{len(run)} "
                f"| {_number(run.yplus_max.max(), '.2f')} | {_number(ok.delta_cd.mean(), '+.6f')} "
                f"| {_number(ok.delta_cd_pct.mean(), '+.2f')} |"
            )
            for p in rows.itertuples(index=False):
                values = (
                    f"{p.cfd_cd:.6f} | {p.delta_cd:+.6f} | {p.delta_cd_pct:+.2f} "
                    f"| {p.xfoil_alpha:.3f} / {p.cfd_alpha:.3f} ({p.delta_alpha:+.3f}) "
                    f"| {p.xfoil_cm:.5f} / {p.cfd_cm:.5f} ({p.delta_cm:+.5f})"
                    if p.status == "ok"
                    else f"— | — | — | {p.xfoil_alpha:.3f} / — | {p.xfoil_cm:.5f} / —"
                )
                details.append(
                    f"| {label} | {re:,} | {p.cl:.2f} | {p.xfoil_cd:.6f} | {values} | {p.status} |"
                )
    if not failures.empty and "reason" in failures:
        lines.extend(["", "### Failed or missing angle cases", ""])
        for reason, count in failures.reason.value_counts().items():
            lines.append(f"- {count} × {reason}")
    lines.extend(["", *_grid_check(matched), *details, ""])
    (out / "summary.md").write_text("\n".join(lines), encoding="utf-8")
    _plot(reference, matched).savefig(out / "comparison.png", dpi=170)
