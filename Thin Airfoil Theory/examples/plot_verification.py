"""Figures for the symmetric Joukowski benchmark at five degrees."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullLocator

INK = "#102b42"
TEAL = "#006b72"
RUST = "#bd4b1b"
# The angular and cosine lift errors almost coincide. Nest the markers.
MESHES = {
    "cosine-x": ("Cosine x", RUST, "s", 8, "--"),
    "uniform-x": ("Uniform x", "#6559a6", "^", 6, ":"),
    "uniform-theta": ("Uniform θ", "#25496e", "o", 3.5, "-"),
    "sqrt-theta": ("Square-root θ", TEAL, "D", 5, "-"),
}


def _frame(ax, title, ylabel, xlabel):
    ax.set_title(title, loc="left", color=INK, weight="bold", fontsize=11, pad=12)
    ax.set_xlabel(xlabel, labelpad=8)
    ax.set_ylabel(ylabel, labelpad=6)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#adbfc5")
    ax.tick_params(which="both", length=0, pad=6, colors="#34495e", labelsize=9)
    ax.grid(axis="y", color="#dbe4e7", linewidth=0.8)
    ax.set_axisbelow(True)


def _convergence(rows):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8))
    fig.subplots_adjust(left=0.069, right=0.977, top=0.71, bottom=0.17, wspace=0.37)
    fig.text(0.02, 0.91, "Joukowski airfoil at 5°", size=16, weight="bold", color=INK)
    fig.text(
        0.02, 0.84, "Four panel distributions on the same section", color="#486074"
    )
    metrics = [
        ("err_cl_circ", "Lift from circulation", r"$|\Delta C_{L,\Gamma}|$"),
        ("cp_max", "Largest surface pressure error", r"$\max\,|\Delta C_p|$"),
        ("cond", "Matrix conditioning", r"$\kappa_2(A)$"),
    ]
    counts = sorted({row["n"] for row in rows})
    for ax, (field, title, label) in zip(axes, metrics):
        _frame(ax, title, label, "Total surface panels")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(counts, labels=[str(n) for n in counts])
        for spacing, (name, color, marker, size, style) in MESHES.items():
            subset = sorted(
                (r for r in rows if r["spacing"] == spacing), key=lambda r: r["n"]
            )
            ax.plot(
                [r["n"] for r in subset],
                [r[field] for r in subset],
                color=color,
                ls=style,
                lw=2.8 if spacing == "cosine-x" else 1.6,
                marker=marker,
                ms=size,
                mew=1.5,
                mfc=color if spacing == "uniform-theta" else "white",
                label=name,
            )
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper right",
        bbox_to_anchor=(0.99, 0.98),
        ncol=4,
        frameon=False,
    )
    return fig


def _pressure(profiles):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8))
    fig.subplots_adjust(left=0.072, right=0.973, top=0.71, bottom=0.17, wspace=0.26)
    fig.text(0.02, 0.91, "Surface pressure at 5°", size=16, weight="bold", color=INK)
    fig.text(
        0.02,
        0.84,
        "Joukowski airfoil   /   640 panels   /   matched chord positions   /   every eighth midpoint marked",
        color="#486074",
    )
    _frame(
        left,
        "Square-root θ spacing",
        r"Pressure coefficient $C_p$",
        r"Chord position $x/c$",
    )
    _frame(
        right,
        "Larger error of the two surfaces",
        r"$|\Delta C_p|$",
        r"Chord position $x/c$  (logit scale)",
    )
    for spacing in ("sqrt-theta", "uniform-theta"):
        label, colour, _, _, style = MESHES[spacing]
        rows = [r for r in profiles if r["n"] == 640 and r["spacing"] == spacing]
        errors = []
        for side, color in (("upper", TEAL), ("lower", RUST)):
            points = sorted(
                (r for r in rows if r["side"] == side), key=lambda r: r["x"]
            )
            x, exact, numeric = np.array(
                [(p["x"], p["cp_exact"], p["cp_num"]) for p in points]
            ).T
            if spacing == "sqrt-theta":
                left.plot(
                    x, exact, color=color, lw=2, label=side.capitalize() + " exact"
                )
                left.plot(
                    x,
                    numeric,
                    "-o",
                    lw=0.75,
                    markevery=8,
                    ms=4.2,
                    mfc="white",
                    mew=0.9,
                    color=color,
                    label=side.capitalize() + " panels",
                )
            errors.append(abs(numeric - exact))
        # The two faces share stations because the geometry and mesh are symmetric.
        right.semilogy(
            x,
            np.maximum(*errors),
            label=label,
            color=colour,
            lw=1.7,
            ls="--" if spacing == "uniform-theta" else style,
        )
    left.invert_yaxis()
    right.set_xscale("logit")
    ticks = [0.0001, 0.01, 0.5, 0.99, 0.9999]
    right.set_xticks(ticks, labels=[str(x) for x in ticks])
    right.xaxis.set_minor_locator(NullLocator())
    left.legend(loc="upper right", ncol=2, frameon=False, fontsize=9)
    right.legend(loc="upper center", ncol=2, frameon=False, fontsize=9)
    return fig


def plot_verification(rows, profiles, out):
    """Write convergence and matched-pressure comparisons to the results directory."""
    out.mkdir(parents=True, exist_ok=True)
    for name, figure in (
        ("joukowski", _convergence(rows)),
        ("pressure", _pressure(profiles)),
    ):
        figure.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(figure)
