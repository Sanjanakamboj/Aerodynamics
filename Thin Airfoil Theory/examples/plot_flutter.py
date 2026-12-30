"""Plot the coupled stability boundaries, free responses and neutral motion."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

from examples.plot_validation import INK, MUTED, RUST, TEAL, _frame, _header

GRID = "#9cb3bc"


def _values(rows, name):
    return np.array([row[name] for row in rows], dtype=float)


def _panels():
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.2))
    fig.subplots_adjust(left=0.06, right=0.976, top=0.74, bottom=0.15, wspace=0.28)
    return fig, axes


def _stability(modes, transition):
    fig, (freq, damping, pole) = _panels()
    uf, ud = transition["U_wagner"], transition["U_divergence"]
    for ax, title in (
        (freq, "Oscillation frequency  (Hz)"),
        (damping, "Modal damping ratio  (%)"),
        (pole, "Largest real pole  (1/s)"),
    ):
        _frame(ax, title)
        ax.set(
            xlabel="Airspeed  (m/s)",
            xlim=(0, max(r["U_ms"] for r in modes)),
            xticks=np.arange(0, 101, 20),
        )
        ax.axvline(uf, color=RUST, lw=1.2, ls="--")
        ax.axvline(ud, color=MUTED, lw=1.2, ls=":")
        if ax is not freq:
            ax.axhline(0, color=GRID, lw=1)
    for name, colour in (("low", TEAL), ("high", RUST)):
        rows = sorted(
            (r for r in modes if r["branch"] == name), key=lambda r: r["U_ms"]
        )
        speed = _values(rows, "U_ms")
        freq.plot(
            speed,
            _values(rows, "freq_Hz"),
            lw=2.1,
            color=colour,
            label=f"Initially {name} frequency",
        )
        damping.plot(speed, _values(rows, "damping_pct"), lw=2.1, color=colour)
        if name == "low":
            pole.plot(speed, _values(rows, "real_pole_per_s"), lw=2.1, color=INK)
    for ax, u, label, colour in (
        (damping, uf, "Flutter", RUST),
        (pole, ud, "Divergence", INK),
    ):
        ax.plot(u, 0, "o", color=colour, ms=7, mec="white")
        ax.annotate(
            f"{label}\n{u:.2f} m/s",
            (u, 0),
            xytext=(-92 if ax is pole else -18, -14),
            textcoords="offset points",
            ha="right",
            va="top",
            arrowprops={"arrowstyle": "-", "color": colour, "lw": 0.8},
            color=colour,
            weight="bold",
            size=10,
        )
    _header(
        fig,
        freq,
        "When the oscillation stops decaying",
        "Jones approximation to Wagner’s function   /   Flutter begins as modal damping crosses zero   /   A real pole reaches zero at static divergence",
        0.92,
    )
    return fig


def _response(traces):
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 6.5), sharex=True)
    fig.subplots_adjust(
        left=0.07, right=0.977, top=0.8, bottom=0.11, hspace=0.19, wspace=0.22
    )
    for col, (regime, label, colour) in enumerate(
        (
            ("below", "Below flutter", TEAL),
            ("neutral", "At flutter", INK),
            ("above", "Above flutter", RUST),
        )
    ):
        rows = sorted(
            (r for r in traces if r["regime"] == regime), key=lambda r: r["time_s"]
        )
        t = _values(rows, "time_s")
        for ax, field in zip(axes[:, col], ("alpha_deg", "h_mm"), strict=True):
            title = (
                f"{label}   /   {rows[0]['U_ms']:.2f} m/s"
                if field == "alpha_deg"
                else None
            )
            _frame(ax, title)
            ax.axhline(0, lw=1, color=GRID)
            ax.plot(t, _values(rows, field), lw=1.7, color=colour)
            ax.set_xlim(t[0], t[-1])
        axes[1, col].set_xlabel("Time  (s)")
    axes[0, 0].set_ylabel("Pitch  (°)")
    axes[1, 0].set_ylabel("Downward plunge  (mm)")
    fig.text(
        0.02,
        0.934,
        "Free response to the same initial pitch",
        size=16,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.02,
        0.868,
        "Jones approximation to Wagner’s function   /   Initial pitch 0.5° with zero rates and wake states   /   Each panel uses its own vertical scale",
        size=10,
        color=MUTED,
    )
    return fig


def _mode(cycle, transition):
    fig, (plate, path, work) = _panels()
    _frame(plate, "Section position   /   ¼ cycle apart")
    _frame(path, "Pitch and plunge")
    _frame(work, "Cumulative work per span  (J/m)")
    phase = _values(cycle, "phase_deg")
    pitch, plunge = _values(cycle, "alpha_deg"), _values(cycle, "h_mm")
    path.plot(pitch, plunge, color=INK, lw=1.6)
    plate.axhline(0, color=GRID, lw=1)
    for angle, colour in zip(
        (0, 90, 180, 270), (RUST, TEAL, INK, "#78579b"), strict=True
    ):
        i = np.argmin(abs(phase - angle))
        row = cycle[i]
        plate.plot(
            [0, 1], [row["LE_mm"], row["TE_mm"]], color=colour, lw=2, label=f"{angle}°"
        )
        plate.plot(0.35, -row["h_mm"], "o", color=colour, mec="white", ms=7)
        path.plot(pitch[i], plunge[i], "o", color=colour, mec="white", ms=8)
    plate.set(
        xlabel="Chord position  x/c",
        ylabel="Upwards displacement  (mm)",
        xticks=[0, 0.35, 1],
    )
    path.set(xlabel="Pitch  (°)", ylabel="Downward plunge  (mm)")
    work.plot(phase, _values(cycle, "work_aero_Jm"), color=TEAL, lw=2, label="Air")
    work.plot(
        phase,
        _values(cycle, "work_loss_Jm"),
        color=RUST,
        lw=2,
        ls="--",
        label="Damping loss",
    )
    work.set(xlabel="Phase  (°)", xticks=np.arange(0, 361, 90))
    work.plot(phase[-1], cycle[-1]["work_aero_Jm"], "o", ms=7, mec="white", color=INK)
    work.margins(y=0.18)
    work.legend(loc="upper center", ncol=2, frameon=False, fontsize=9, labelcolor=INK)
    path.xaxis.set_major_locator(MaxNLocator(5))
    _header(
        fig,
        plate,
        f"At flutter the air replaces {cycle[-1]['work_loss_Jm']:.3f} J/m lost per cycle",
        f"Theodorsen solution at {transition['U_theodorsen']:.2f} m/s   /   Pitch amplitude set to 1°   /   Dots on the section mark the elastic axis   /   Vertical motion enlarged",
        0.92,
    )
    return fig


def _design(sensitivity, envelope, transition):
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.0))
    fig.subplots_adjust(
        left=0.07, right=0.975, top=0.825, bottom=0.09, wspace=0.22, hspace=0.47
    )
    params = (
        ("p", "Elastic axis", "Chord position  (%)", 100, 0.35),
        ("cg", "Centre of mass", "Chord position  (%)", 100, 0.4),
        ("kt", "Pitch stiffness", "Pitch stiffness multiplier", 1, 1),
        ("sigma", "Plunge stiffness", r"Frequency ratio  $\omega_h/\omega_0$", 1, 0.4),
        ("zeta", "Structural damping", "Uncoupled damping ratio  (%)", 100, 0.005),
    )
    for i, (name, title, xlabel, scale, baseline) in enumerate(params):
        ax = axes.flat[i]
        _frame(ax, title)
        rows = sorted(
            (r for r in sensitivity if r["parameter"] == name), key=lambda r: r["value"]
        )
        x = scale * _values(rows, "value")
        ax.plot(x, _values(rows, "U_flutter"), color=TEAL, lw=2, label="Flutter")
        ax.plot(
            x,
            _values(rows, "U_divergence"),
            color=RUST,
            lw=2,
            ls="--",
            label="Divergence",
        )
        ax.plot(
            scale * baseline,
            transition["U_theodorsen"],
            "o",
            color=INK,
            ms=7,
            mec="white",
            label="Baseline",
        )
        ax.set_xlabel(xlabel)
        ax.xaxis.set_major_locator(MaxNLocator(6))
        if i % 3 == 0:
            ax.set_ylabel("Airspeed  (m/s)")
        if name in ("p", "cg"):
            xp = 100 * transition[name + "_switch"]
            up = transition["U_switch" if name == "p" else "U_divergence"]
            ax.plot(xp, up, "D", color=INK, ms=6, mec="white")
            ax.annotate(
                f"Switch at {xp:.2f}%",
                (xp, up),
                xytext=(26, 55 if name == "p" else 26),
                textcoords="offset points",
                ha="right" if name == "p" else "left",
                color=INK,
                weight="bold",
                size=9,
                arrowprops={"arrowstyle": "-", "color": MUTED},
            )
    ax = axes[1, 2]
    _frame(ax, "First instability  (m/s)")
    ax.grid(False)
    p, kt = [np.unique(_values(envelope, key)) for key in ("p", "kt")]
    ordered = sorted(envelope, key=lambda r: (r["kt"], r["p"]))
    colour = LinearSegmentedColormap.from_list(
        "limit", ["#eff6f7", "#61b5b5", TEAL, INK]
    )
    values = _values(ordered, "U_first").reshape(len(kt), len(p))
    diff = (_values(ordered, "U_flutter") - _values(ordered, "U_divergence")).reshape(
        values.shape
    )
    im = ax.pcolormesh(100 * p, kt, values, cmap=colour, shading="nearest")
    ax.contour(100 * p, kt, diff, levels=[0], colors="white", linewidths=1.6)
    ax.set(xlim=(100 * p.min(), 100 * p.max()), ylim=(kt.min(), kt.max()))
    for loc, text in ((0.36, "Flutter"), (0.87, "Divergence")):
        ax.text(
            loc,
            0.77,
            text,
            transform=ax.transAxes,
            weight="bold",
            size=9,
            color="white",
            ha="center",
            va="center",
            rotation=90 if loc > 0.8 else 0,
        )
    ax.plot(35, 1, "o", ms=7, color=INK, mec="white")
    ax.set(
        xlabel="Elastic axis  (% chord)",
        ylabel="Pitch stiffness multiplier",
        xticks=[28, 32, 36, 40, 44],
    )
    cb = fig.colorbar(im, ax=ax, pad=0.03, aspect=22)
    cb.ax.tick_params(length=0, colors=MUTED, labelsize=9)
    cb.outline.set_visible(False)
    _header(
        fig,
        axes[0, 0],
        "Which instability occurs first?",
        "Theodorsen solution   /   Each curve varies one input   /   The lower speed governs   /   The white line on the map separates flutter from divergence",
        0.94,
    )
    return fig


def plot_flutter(out, modes, traces, sensitivity, envelope, cycle, transition):
    """Export figures directly from the data used for the CSV tables."""
    for name, fig in (
        ("stability", _stability(modes, transition)),
        ("response", _response(traces)),
        ("mode", _mode(cycle, transition)),
        ("design", _design(sensitivity, envelope, transition)),
    ):
        fig.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(fig)
