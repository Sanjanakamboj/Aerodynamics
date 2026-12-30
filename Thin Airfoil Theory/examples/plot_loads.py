"""Dimensional loads per metre of span for the Phase 5 comparison."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from airfoil_panel import naca4_coords
from examples.plot_validation import INK, MUTED, RUST, TEAL, _frame, _header

SECTIONS = (("0012", TEAL), ("2412", RUST), ("4412", "#6753a3"))


def _loads(tables):
    fig, (load, torque) = plt.subplots(1, 2, figsize=(13.5, 5.5))
    fig.subplots_adjust(left=0.067, right=0.977, top=0.737, bottom=0.16, wspace=0.24)
    _frame(load, "Chordwise distribution of the normal force")
    _frame(torque, "Torque about the elastic axis")
    load.set(
        xlim=(0, 1),
        xlabel="Chord position  x/c",
        ylabel="Mean normal load per plan area  (kPa)",
    )
    torque.set(
        xlim=(0.15, 0.60),
        xticks=np.arange(15, 61, 5) / 100,
        xlabel="Elastic axis position  x/c",
        ylabel="Torque per unit span  (N·m/m)",
    )
    torque.axhline(0, color="#8ca1af", lw=1)
    torque.axvline(0.30, color=MUTED, ls=":", lw=1.2)
    torque.text(
        0.30,
        0.95,
        "30% chord",
        ha="center",
        color=MUTED,
        transform=torque.get_xaxis_transform(),
        fontsize=9,
        backgroundcolor="white",
    )

    # Keep the comparison above the aft part of the pressure traces.
    load.add_patch(
        plt.Rectangle(
            (0.31, 0.63),
            0.69,
            0.36,
            transform=load.transAxes,
            facecolor="white",
            edgecolor="none",
        )
    )

    def cell(x, y, text, **kwargs):
        load.text(x, y, text, transform=load.transAxes, **kwargs)

    cell(0.33, 0.93, "Section", fontsize=9, color=MUTED)
    cell(0.70, 0.93, "Centre of pressure", ha="right", fontsize=9, color=MUTED)
    cell(0.98, 0.93, "Torque at 30%", ha="right", fontsize=9, color=MUTED)

    def matched(table, name, key):
        return sorted(
            (
                r
                for r in tables[table]
                if r["airfoil"] == name
                and r["model"] == "sharp"
                and r["n_panels"] == 1280
                and r["cl_target"] == 0.60
            ),
            key=lambda r: r[key],
        )

    for i, (name, colour) in enumerate(SECTIONS):
        strips = matched("strips", name, "x_mid")
        axes = matched("axes", name, "x_ea")
        # q = 1 kPa. Join the strip averages at their nominal midpoints.
        load.plot(
            [r["x_mid"] for r in strips],
            [r["dcy_dx"] for r in strips],
            lw=2,
            color=colour,
            label=f"NACA {name}",
        )
        torque.plot(
            [r["x_ea"] for r in axes],
            [r["m_ea_Nm_m"] for r in axes],
            lw=2,
            color=colour,
        )
        point = next(r for r in axes if np.isclose(r["x_ea"], 0.30))
        cp, moment = point["x_cp"], point["m_ea_Nm_m"]
        torque.plot(cp, 0, "o", color=colour, mfc="white", ms=6, mew=1.6)
        torque.plot(0.30, moment, "o", color=colour, mec="white", ms=7)
        y = 0.84 - 0.087 * i
        cell(0.33, y, name, color=colour, weight="bold")
        cell(0.70, y, f"{cp:.1%} chord", ha="right", color=INK)
        cell(0.98, y, f"{moment:+.1f} N·m/m".replace("-", "−"), ha="right", color=INK)
    _header(
        fig,
        load,
        "Equal lift, different torsion",
        "900 N/m lift   /   $C_L$ = 0.60   /   1.5 m chord   /   1 kPa dynamic pressure   /   Sharp trailing edge   /   Open circles mark zero torque   /   Positive torque is nose up",
        0.925,
    )
    return fig


def _hinges(flaps):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.1), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.72, bottom=0.17, wspace=0.09)
    fixed = next(r["alpha_deg"] for r in flaps if r["mode"] == "fixed")
    x, y = naca4_coords(0.02, 0.4, 0.12, 160, sharp_te=True)
    for ax, h in zip(axes, sorted({r["h"] for r in flaps}), strict=True):
        _frame(ax, f"Hinge at {h:.0%} chord")
        ax.set(
            xlim=(-11, 14.5), xticks=[-10, -5, 0, 5, 10], xlabel="Flap deflection  (°)"
        )
        ax.axhline(0, color="#8ca1af", lw=1)
        for mode, ls, mk, colour, label in (
            ("fixed", "--", "s", RUST, f"Fixed α = {fixed:.2f}°"),
            ("retrimmed", "-", "o", TEAL, "Fixed $C_L$ = 0.60"),
        ):
            points = sorted(
                (r for r in flaps if r["h"] == h and r["mode"] == mode),
                key=lambda r: r["delta_deg"],
            )
            ax.plot(
                [r["delta_deg"] for r in points],
                [r["H_Nm_m"] for r in points],
                color=colour,
                ls=ls,
                marker=mk,
                ms=5.5,
                mec="white",
                mew=0.7,
                lw=2,
                label=label,
            )
            last = points[-1]["H_Nm_m"]
            ax.annotate(
                f"{last:.1f}".replace("-", "−"),
                (points[-1]["delta_deg"], last),
                xytext=(7, 2 if mode == "retrimmed" else -2),
                textcoords="offset points",
                va="center",
                color=colour,
                fontsize=9,
                backgroundcolor="white",
            )

        # Undeformed section with the pressure integration region shaded.
        profile = ax.inset_axes([0.025, 0.12, 0.50, 0.17])
        profile.fill(x, y, color="#c8d7df")
        aft = profile.fill(x, y, color=INK)[0]
        aft.set_clip_path(plt.Rectangle((h, -1), 1 - h, 2, transform=profile.transData))
        profile.plot([h, h], [-0.095, 0.095], lw=1, color=INK)
        profile.set_aspect("equal")
        profile.set_axis_off()
    axes[0].set_ylabel("Hinge moment per unit span  (N·m/m)")
    _header(
        fig,
        axes[0],
        "NACA 2412 sealed flap",
        "1.5 m chord   /   1 kPa dynamic pressure   /   Positive deflection moves the trailing edge down   /   Positive moment acts in that direction",
        0.92,
    )
    return fig


def save_all_plots(tables, out_dir):
    """Save the equal-lift and control-surface comparisons."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, fig in (("loads", _loads(tables)), ("hinges", _hinges(tables["flaps"]))):
        fig.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(fig)
