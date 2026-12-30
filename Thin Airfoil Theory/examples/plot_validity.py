"""Sharp-edge thin-airfoil and panel load comparisons on the Phase 3 grid."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch

from airfoil_panel.validity import ANGLES, TOL_CL, TOL_CM

INK = "#102b42"
MUTED = "#486074"
COLORS = {
    "within": "#006b72",
    "outside": "#f3dfd3",
    "borderline": "#db791d",
    "unresolved": "#6652a0",
}


def _sharp_grid(cases):
    """Keep one decision per geometry and angle. Missing cells are not failures."""
    cells = {}
    for r in cases:
        if r["edge"] != "sharp":
            continue
        key = (r["m"], r["p"], r["t"], r["alpha_deg"])
        if key in cells or r["status"] not in COLORS:
            raise ValueError(f"Duplicate or invalid sharp-edge case at {key}")
        cells[key] = r["status"]

    def series(m, p, t):
        try:
            return [cells[m / 100, p / 100, t / 100, a] for a in ANGLES]
        except KeyError as exc:
            raise ValueError(f"Missing sharp-edge case at {exc.args[0]}") from exc

    return series


def _panels(title, subtitle):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.9), sharey=True)
    fig.subplots_adjust(left=0.064, right=0.978, top=0.715, bottom=0.17, wspace=0.09)
    fig.text(0.02, 0.91, title, size=16, weight="bold", color=INK)
    fig.text(0.02, 0.837, subtitle, size=10, color=MUTED)
    for ax in axes:
        ax.tick_params(length=0, pad=6, colors=MUTED, labelsize=9)
        ax.spines[:].set_visible(False)
    return fig, axes


def _tiles(ax, grid, title, cmap, vmax):
    ax.set_title(title, loc="left", color=INK, weight="bold", fontsize=11, pad=9)
    height, width = grid.shape
    ax.pcolormesh(grid, cmap=cmap, vmin=0, vmax=vmax, edgecolors="white", linewidth=0.6)
    ax.set(xlim=(0, width), ylim=(0, height))


def _agreement(series, limits):
    fig, axes = _panels(
        "Agreement in lift and quarter-chord moment",
        "Thin airfoil theory and the sharp-edge panel model   /   "
        + limits
        + "   /   Mesh and force checks applied",
    )
    labels = [Patch(facecolor=c, label=s.capitalize()) for s, c in COLORS.items()]
    fig.legend(
        handles=labels,
        loc="upper right",
        bbox_to_anchor=(0.987, 0.982),
        ncol=4,
        frameon=False,
        handlelength=1.3,
        columnspacing=1.4,
        labelcolor=INK,
    )
    cmap = ListedColormap(list(COLORS.values()))
    codes = {status: i for i, status in enumerate(COLORS)}
    thickness = range(2, 25, 2)
    for ax, (m, p) in zip(axes, [(0, 0), (2, 40), (4, 40)]):
        grid = np.array([[codes[s] for s in series(m, p, t)] for t in thickness])
        label = "Symmetric" if not m else f"{m}% camber at {p}% chord"
        _tiles(ax, grid, f"NACA {m}{p // 10}xx   /   {label}", cmap, len(codes) - 1)
        ticks = np.array([-8, -4, 0, 4, 8, 12, 15])
        ax.set_xticks(ticks - ANGLES[0] + 0.5, labels=ticks)
        ax.set_xlabel("Angle of attack (°)", color=INK, labelpad=8)
    axes[0].set_yticks(np.arange(len(thickness)) + 0.5, labels=thickness)
    axes[0].set_ylabel("Thickness (% chord)", color=INK, labelpad=8)
    return fig


def _camber(series, limits):
    fig, axes = _panels(
        "Effect of camber on load agreement",
        "Thin airfoil theory and the sharp-edge panel model   /   −8° to 15° in 1° steps   /   "
        + limits
        + "   /   Mesh and force checks applied",
    )
    cmap = LinearSegmentedColormap.from_list(
        "counts", ["#f3f7f8", "#a5d8d0", "#08777c", INK]
    )
    key = fig.add_axes([0.765, 0.933, 0.208, 0.023])
    key.imshow(
        np.arange(25)[None, :], aspect="auto", cmap=cmap, interpolation="nearest"
    )
    key.set_xticks(range(0, 25, 6))
    key.set_yticks([])
    key.tick_params(length=0, pad=3, labelsize=8, colors=MUTED)
    key.spines[:].set_visible(False)
    fig.text(0.752, 0.929, "Angles within limits (of 24)", ha="right", color=INK)
    camber, position = range(1, 7), range(20, 81, 10)
    for ax, t in zip(axes, [4, 12, 20]):
        grid = np.array(
            [[series(m, p, t).count("within") for p in position] for m in camber]
        )
        _tiles(ax, grid, f"{t}% thickness", cmap, len(ANGLES))
        for (i, j), count in np.ndenumerate(grid):
            ax.text(
                j + 0.5,
                i + 0.5,
                str(count),
                ha="center",
                va="center",
                color="white" if count >= 15 else "#031517",
                size=10,
            )
        ax.set_xticks(np.arange(len(position)) + 0.5, labels=position)
        ax.set_xlabel("Position of maximum camber (% chord)", color=INK, labelpad=8)
    axes[0].set_yticks(np.arange(len(camber)) + 0.5, labels=camber)
    axes[0].set_ylabel("Maximum camber (% chord)", color=INK, labelpad=8)
    return fig


def plot_validity(cases, out):
    """Write two complementary views of the same joint load classifications."""
    series = _sharp_grid(cases)
    limits = (
        rf"$|\Delta C_L| \leq {TOL_CL:g}$ and $|\Delta C_{{m,c/4}}| \leq {TOL_CM:g}$"
    )
    out.mkdir(parents=True, exist_ok=True)
    for name, plot in (("agreement", _agreement), ("camber", _camber)):
        fig = plot(series, limits)
        fig.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(fig)
