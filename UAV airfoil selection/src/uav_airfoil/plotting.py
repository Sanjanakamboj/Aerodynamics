"""Plot generation.

Functions above the "Milestone 2" marker are the original Milestone 1
single-airfoil/single-Re verification plots and are unchanged. Everything below it is
Milestone 2's *data-quality* diagnostic plotting (convergence maps, metric-vs-Reynolds
trends, per-airfoil Re overlays) -- these characterize the dataset, they do not rank or
select candidates. Cross-candidate trade-study visualization belongs to Milestone 3/4.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_verification_polars(
    data: pd.DataFrame,
    title: str,
    out_path: Path,
) -> None:
    """Four-panel Cl-alpha, Cd-Cl (drag polar), L/D-Cl, Cm-alpha figure for one run."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))

    ax = axes[0, 0]
    ax.plot(data["alpha"], data["CL"], marker="o", ms=3)
    ax.set_xlabel("alpha [deg]")
    ax.set_ylabel("$c_l$")
    ax.set_title("Lift curve")
    ax.grid(alpha=0.3)

    ax = axes[0, 1]
    ax.plot(data["CD"], data["CL"], marker="o", ms=3)
    ax.set_xlabel("$c_d$")
    ax.set_ylabel("$c_l$")
    ax.set_title("Drag polar")
    ax.grid(alpha=0.3)

    ax = axes[1, 0]
    ld = data["CL"] / data["CD"]
    ax.plot(data["CL"], ld, marker="o", ms=3)
    ax.set_xlabel("$c_l$")
    ax.set_ylabel("$c_l/c_d$")
    ax.set_title("Lift-to-drag ratio")
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    ax.plot(data["alpha"], data["CM"], marker="o", ms=3, color="tab:red")
    ax.set_xlabel("alpha [deg]")
    ax.set_ylabel("$c_m$ (c/4)")
    ax.set_title("Pitching moment")
    ax.grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_panel_sensitivity(
    results: dict[int, pd.DataFrame],
    title: str,
    out_path: Path,
) -> None:
    """Overlay Cl-alpha and drag-polar curves for several panel counts."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for n_panels, data in sorted(results.items()):
        axes[0].plot(data["alpha"], data["CL"], marker="o", ms=3, label=f"{n_panels} panels")
        axes[1].plot(data["CD"], data["CL"], marker="o", ms=3, label=f"{n_panels} panels")

    axes[0].set_xlabel("alpha [deg]")
    axes[0].set_ylabel("$c_l$")
    axes[0].set_title("Lift curve vs. panel count")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_xlabel("$c_d$")
    axes[1].set_ylabel("$c_l$")
    axes[1].set_title("Drag polar vs. panel count")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_reynolds_trend(
    results: dict[float, pd.DataFrame],
    title: str,
    out_path: Path,
) -> None:
    """Overlay Cl-alpha and drag-polar curves across Reynolds numbers."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for re, data in sorted(results.items()):
        label = f"Re={re:,.0f}"
        axes[0].plot(data["alpha"], data["CL"], marker="o", ms=3, label=label)
        axes[1].plot(data["CD"], data["CL"], marker="o", ms=3, label=label)

    axes[0].set_xlabel("alpha [deg]")
    axes[0].set_ylabel("$c_l$")
    axes[0].set_title("Lift curve vs. Reynolds number")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].set_xlabel("$c_d$")
    axes[1].set_ylabel("$c_l$")
    axes[1].set_title("Drag polar vs. Reynolds number")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------- Milestone 2 ---


def plot_airfoil_re_overlay_full(
    results: dict[float, pd.DataFrame],
    title: str,
    out_path: Path,
) -> None:
    """4-panel Cl-alpha / Cd-Cl / L-D-Cl / Cm-alpha overlay across Reynolds numbers,
    for one airfoil -- the M2 per-airfoil data-quality overlay (extends the M1
    2-panel plot_reynolds_trend with L/D and Cm so pitching-moment and efficiency
    behavior across Re are visible in the same figure, not just lift and drag)."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for re, data in sorted(results.items()):
        if data.empty:
            continue
        label = f"Re={re:,.0f}"
        axes[0, 0].plot(data["alpha"], data["CL"], marker="o", ms=2.5, label=label)
        axes[0, 1].plot(data["CD"], data["CL"], marker="o", ms=2.5, label=label)
        ld = data["CL"] / data["CD"]
        axes[1, 0].plot(data["CL"], ld, marker="o", ms=2.5, label=label)
        axes[1, 1].plot(data["alpha"], data["CM"], marker="o", ms=2.5, label=label)

    axes[0, 0].set_xlabel("alpha [deg]")
    axes[0, 0].set_ylabel("$c_l$")
    axes[0, 0].set_title("Lift curve")
    axes[0, 0].legend(fontsize=7)
    axes[0, 0].grid(alpha=0.3)

    axes[0, 1].set_xlabel("$c_d$")
    axes[0, 1].set_ylabel("$c_l$")
    axes[0, 1].set_title("Drag polar")
    axes[0, 1].legend(fontsize=7)
    axes[0, 1].grid(alpha=0.3)

    axes[1, 0].set_xlabel("$c_l$")
    axes[1, 0].set_ylabel("$c_l/c_d$")
    axes[1, 0].set_title("Lift-to-drag ratio")
    axes[1, 0].legend(fontsize=7)
    axes[1, 0].grid(alpha=0.3)

    axes[1, 1].set_xlabel("alpha [deg]")
    axes[1, 1].set_ylabel("$c_m$ (c/4)")
    axes[1, 1].set_title("Pitching moment")
    axes[1, 1].legend(fontsize=7)
    axes[1, 1].grid(alpha=0.3)

    fig.suptitle(title)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_convergence_heatmap(
    convergence_df: pd.DataFrame,
    out_path: Path,
    title: str = "Convergence fraction by airfoil / Reynolds number",
) -> None:
    """Heatmap of convergence_fraction over (airfoil, Re) -- a data-quality map, not a
    performance comparison. convergence_df must have columns airfoil, reynolds,
    convergence_fraction."""
    airfoils = sorted(convergence_df["airfoil"].unique())
    reynolds = sorted(convergence_df["reynolds"].unique())
    grid = np.full((len(airfoils), len(reynolds)), np.nan)
    for i, af in enumerate(airfoils):
        for j, re in enumerate(reynolds):
            row = convergence_df[
                (convergence_df["airfoil"] == af) & (convergence_df["reynolds"] == re)
            ]
            if not row.empty:
                grid[i, j] = row["convergence_fraction"].iloc[0]

    fig, ax = plt.subplots(figsize=(1.6 * len(reynolds) + 2, 1.1 * len(airfoils) + 2))
    im = ax.imshow(grid, cmap="RdYlGn", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(reynolds)))
    ax.set_xticklabels([f"{r:,.0f}" for r in reynolds], rotation=45, ha="right")
    ax.set_yticks(range(len(airfoils)))
    ax.set_yticklabels(airfoils)
    ax.set_xlabel("Reynolds number")
    ax.set_title(title)
    for i in range(len(airfoils)):
        for j in range(len(reynolds)):
            if not np.isnan(grid[i, j]):
                ax.text(j, i, f"{grid[i, j]:.0%}", ha="center", va="center", fontsize=9,
                         color="black")
    fig.colorbar(im, ax=ax, label="Fraction of requested alphas converged")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_metric_vs_reynolds(
    summary_df: pd.DataFrame,
    metric_col: str,
    ylabel: str,
    title: str,
    out_path: Path,
) -> None:
    """One metric (e.g. CLmax, CDmin, LDmax) vs. Reynolds number, one line per airfoil.

    This is a data-quality/trend-shape plot (does the metric move smoothly and
    physically with Re for each candidate) -- explicitly not a ranking plot; no
    candidate is highlighted or declared best here.
    """
    fig, ax = plt.subplots(figsize=(7, 5))
    for af, grp in summary_df.groupby("airfoil"):
        grp = grp.sort_values("reynolds")
        ax.plot(grp["reynolds"], grp[metric_col], marker="o", label=af)
    ax.set_xlabel("Reynolds number")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
