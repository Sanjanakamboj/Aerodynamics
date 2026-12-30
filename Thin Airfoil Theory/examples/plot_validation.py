"""Measured forces and surface pressures against the two inviscid models."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullLocator

from airfoil_panel.validation import LOW_ALPHA_MAX

INK = "#102b42"
MUTED = "#486074"
TEAL = "#006b72"
RUST = "#bd4b1b"


def _frame(ax, title=None):
    if title:
        ax.set_title(title, loc="left", color=INK, weight="bold", fontsize=11, pad=10)
    ax.spines[:].set_visible(False)
    ax.tick_params(which="both", length=0, pad=6, colors=MUTED, labelsize=9)
    ax.grid(axis="y", color="#dbe4e7", linewidth=0.8)
    ax.set_axisbelow(True)


def _header(fig, legend_ax, title, subtitle, y):
    fig.text(0.02, y, title, size=16, weight="bold", color=INK)
    fig.text(0.02, 2 * y - 1, subtitle, size=10, color=MUTED)
    handles, labels = legend_ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="center right",
        bbox_to_anchor=(0.99, y + 0.06 / fig.get_figheight()),
        frameon=False,
        labelcolor=INK,
        ncol=len(labels),
        fontsize=9.5,
        columnspacing=1.3,
        handletextpad=0.6,
    )


def _forces(rows):
    fig, axes = plt.subplots(
        3, 2, figsize=(12.5, 8.0), sharex="col", sharey="row", height_ratios=(1.6, 1, 1)
    )
    fig.subplots_adjust(
        left=0.08, right=0.98, top=0.815, bottom=0.09, hspace=0.18, wspace=0.085
    )
    series = [
        ("ladson120", "NACA 0012   /   Ladson, 120 grit   /   Re = 6 million"),
        ("wsu", "NACA 2412   /   Wichita State, tripped   /   Re = 2.2 million"),
    ]
    for col, (key, title) in enumerate(series):
        points = sorted(
            (r for r in rows if r["series"] == key), key=lambda r: r["alpha_deg"]
        )

        def values(field, points=points):
            return np.array([r[field] for r in points], dtype=float)

        alpha = values("alpha_deg")
        lift, delta, moment = axes[:, col]
        for ax in (lift, delta, moment):
            _frame(ax, title if ax is lift else None)
            ax.axvspan(-LOW_ALPHA_MAX, LOW_ALPHA_MAX, color="#ecf4f6", zorder=-1)
            ax.axhline(0, color="#9cb3bc", lw=0.8)
        for ax, q in [(lift, "cl"), (moment, "cm")]:
            ax.plot(
                alpha,
                values(q + "_exp"),
                "o",
                color=INK,
                ms=5,
                mec="white",
                mew=0.8,
                zorder=3,
                label="Wind tunnel",
            )
        for model, label, colour, ls in (
            ("panel", "Panel solver", TEAL, "-"),
            ("tat", "Thin airfoil theory", RUST, "--"),
        ):
            cl = values("cl_" + model)
            lift.plot(alpha, cl, ls, color=colour, lw=2, label=label)
            moment.plot(alpha, values("cm_" + model), ls, color=colour, lw=2)
            delta.plot(
                alpha, cl - values("cl_exp"), ls, color=colour, lw=1.7, marker="o", ms=3
            )
        moment.set(
            xlabel="Angle of attack (°)", xticks=np.arange(-4, 21, 4), xlim=(-6.5, 20)
        )
    for ax, label in zip(
        axes[:, 0],
        (r"Lift  $C_L$", r"Lift error  $\Delta C_L$", r"Moment  $C_{m,c/4}$"),
    ):
        ax.set_ylabel(label, color=INK, labelpad=7)
    _header(
        fig,
        axes[0, 0],
        "Lift and quarter-chord moment",
        f"Shading marks the lift fit (|α| ≤ {LOW_ALPHA_MAX:g}°)   /   Error = prediction − measurement   /   Wichita State points digitised from Fig. 6",
        0.944,
    )
    return fig


def _pressures(rows, series):
    wsu = series == "wsu"
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.85), sharey=wsu)
    fig.subplots_adjust(
        left=0.068, right=0.978, top=0.726, bottom=0.165, wspace=0.10 if wsu else 0.18
    )
    selected = [
        r
        for r in rows
        if r["series"] == series
        and r["cp_panel"] is not None
        and np.isfinite(r["cp_panel"])
    ]
    angles = sorted({r["alpha_deg"] for r in selected})
    for ax, angle in zip(axes, angles, strict=True):
        points = [r for r in selected if r["alpha_deg"] == angle]
        title = f"α = {angle:g}°"
        if wsu:
            sep = points[0]["x_sep"]
            title += f"   /   Separation at x/c = {sep:g}"
            ax.axvspan(sep, 1, color="#eeeaf5", zorder=-1)
            ax.axvline(sep, color="#67589e", ls=":", lw=1.7)
            ax.set(xlim=(0, 1), xticks=np.linspace(0, 1, 6))
        else:
            ax.set_xscale("log")
            ticks = [0.003, 0.01, 0.03, 0.1, 0.3, 1]
            ax.set_xticks(ticks, labels=[str(x) for x in ticks])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.set_xlim(0.0018, 1.12)
        _frame(ax, title)
        for side, colour, marker, ls in (
            ("upper", TEAL, "o", "-"),
            ("lower", RUST, "s", "--"),
        ):
            face = sorted(
                (p for p in points if p["side"] == side), key=lambda r: r["x"]
            )
            if not face:
                continue
            x = [r["x"] for r in face]
            prefix = side.capitalize() + " "
            ax.plot(
                x,
                [r["cp_panel"] for r in face],
                ls,
                color=colour,
                lw=2,
                label=prefix + "panel" if wsu else "Panel solver",
            )
            ax.plot(
                x,
                [r["cp_exp"] for r in face],
                marker,
                color=colour if wsu else INK,
                ms=4.5,
                mfc="white",
                mew=1.25,
                label=prefix + "measured" if wsu else "Wind tunnel",
            )
        ax.yaxis.set_inverted(True)
        ax.set_xlabel(
            r"Chord position  $x/c$" + ("" if wsu else "  (log scale)"),
            labelpad=8,
            color=INK,
        )
    axes[0].set_ylabel(r"Pressure coefficient  $C_p$", color=INK, labelpad=8)
    if wsu:
        title = "NACA 2412 pressure near stall"
        subtitle = "Wichita State   /   Re = 2.2 million   /   5% to 90% chord   /   Shading starts at upper-surface separation observed in oil and tuft tests"
    else:
        title = "NACA 0012 upper surface pressure"
        subtitle = "Gregory and O’Reilly   /   Re = 2.88 million   /   Digitised stations within the panel midpoint range   /   Pressure scales vary by angle"
    _header(fig, axes[0], title, subtitle, 0.915)
    return fig


def plot_validation(forces, pressures, out):
    """Plot the force comparison and both pressure surveys at matched stations."""
    out.mkdir(parents=True, exist_ok=True)
    for name, figure in (
        ("forces", _forces(forces)),
        ("pressure", _pressures(pressures, "wsu")),
        ("gregory", _pressures(pressures, "gregory")),
    ):
        figure.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(figure)
