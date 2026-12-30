"""Periodic load response, pitch hysteresis and work by the fluid."""

import matplotlib.pyplot as plt
import numpy as np

from examples.plot_validation import INK, MUTED, RUST, TEAL, _frame, _header


def _frequency_rows(sweep, case):
    return sorted((r for r in sweep if r["case"] == case), key=lambda r: r["k"])


def _compare(ax, rows, field, reference, colour, marker, label):
    """Keep the discrete points visible even when they coincide with the theory."""
    k = [r["k"] for r in rows]
    ax.plot(k, [r[reference] for r in rows], lw=1.8, color=colour)
    ax.plot(
        k,
        [r[field] for r in rows],
        marker,
        color=colour,
        mfc="white",
        mew=1.5,
        ms=5.5,
        label=label,
    )


def _response(sweep):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 7.0), sharex=True, sharey="row")
    fig.subplots_adjust(
        left=0.077, right=0.98, top=0.8, bottom=0.105, wspace=0.1, hspace=0.14
    )
    for col, title in enumerate(
        ("Pure pitch   /   2° amplitude", "Pure plunge   /   3% chord amplitude")
    ):
        rows = _frequency_rows(sweep, ("pitch", "plunge")[col])
        amp, phase = axes[:, col]
        _frame(amp, title)
        _frame(phase)
        phase.axhline(0, color="#8ca1af", lw=1)
        phase.set(
            xlabel="Reduced frequency  k",
            xticks=np.arange(0, 1.01, 0.2),
            xlim=(-0.01, 1.04),
        )
        for key, colour, marker, label in (
            ("CL", TEAL, "o", r"Lift  $C_L$"),
            ("Cm", RUST, "s", r"Moment  $C_m$"),
        ):
            for ax, suffix in ((amp, "amp"), (phase, "deg")):
                _compare(
                    ax,
                    rows,
                    f"{key}_{suffix}",
                    f"{key}_th_{suffix}",
                    colour,
                    marker,
                    label,
                )
    axes[0, 0].set_ylabel("Coefficient amplitude", color=INK)
    axes[1, 0].set_ylabel("Phase relative to motion  (°)", color=INK)
    _header(
        fig,
        axes[0, 0],
        "Lift and moment under harmonic motion",
        "Lines join Theodorsen predictions   /   Markers show the discrete wake solution   /   Positive phase leads the displacement   /   Pivot at 35% chord",
        0.94,
    )
    return fig


def _hysteresis(cycles):
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.8), sharex=True, sharey="row")
    fig.subplots_adjust(
        left=0.078, right=0.98, top=0.8, bottom=0.105, wspace=0.12, hspace=0.19
    )
    for col, k in enumerate((0.05, 0.5, 1.0)):
        rows = sorted(
            (r for r in cycles if r["case"] == "pitch" and r["k"] == k),
            key=lambda r: r["phase_deg"],
        )
        # The stored samples exclude the end point. Repeat the first to close each loop.
        rows.append(rows[0])
        alpha = np.array([r["alpha_deg"] for r in rows])
        half = len(rows) // 2
        for ax, field in zip(axes[:, col], ("CL", "Cm")):
            _frame(ax, f"k = {k:g}" if field == "CL" else None)
            ax.axhline(0, color="#8ca1af", lw=0.9)
            ax.axvline(0, color="#dbe4e7", lw=0.9)
            y = np.array([r[field] for r in rows])
            for start, colour, label in (
                (half, TEAL, "Pitching up"),
                (0, RUST, "Pitching down"),
            ):
                branch = slice(start, start + half + 1)
                ax.plot(alpha[branch], y[branch], color=colour, lw=2, label=label)
                # Follow increasing time even when a loop reverses.
                i = start + half // 2
                ax.annotate(
                    "",
                    xy=(alpha[i + 2], y[i + 2]),
                    xytext=(alpha[i - 2], y[i - 2]),
                    arrowprops={
                        "arrowstyle": "-|>",
                        "lw": 1.7,
                        "color": colour,
                        "mutation_scale": 15,
                    },
                )
        axes[1, col].set(xlabel="Pitch angle  α  (°)", xticks=[-2, -1, 0, 1, 2])
    axes[0, 0].set_ylabel(r"Lift  $C_L$", color=INK)
    axes[1, 0].set_ylabel(r"Moment  $C_m$", color=INK)
    _header(
        fig,
        axes[0, 0],
        "Loads at the same angle on each half of a pitch cycle",
        "Pure pitch about 35% chord   /   Arrows follow time   /   Integrate the moment coefficient over pitch in radians to obtain normalised work per cycle",
        0.94,
    )
    return fig


def _work(sweep, phase_work):
    fig, (freq, phase) = plt.subplots(1, 2, figsize=(13.5, 5.6))
    fig.subplots_adjust(left=0.079, right=0.975, top=0.75, bottom=0.15, wspace=0.24)
    _frame(freq, "Work per cycle across reduced frequencies")
    _frame(phase, "Combined motion at k = 0.2")
    for ax in (freq, phase):
        ax.axhline(0, color="#8ca1af", lw=1)
        ax.set_ylabel(r"Work by the fluid  $W'/(q c^2)$", color=INK)
    for case, colour, marker, label in (
        ("pitch", INK, "s", "Pitch"),
        ("plunge", "#6753a3", "D", "Plunge"),
        ("comb_h_lead90", TEAL, "o", "Plunge leads by 90°"),
        ("comb_h_lag90", RUST, "^", "Plunge lags by 90°"),
    ):
        _compare(
            freq, _frequency_rows(sweep, case), "work", "work_th", colour, marker, label
        )
    freq.set(
        xlabel="Reduced frequency  k",
        xticks=np.arange(0, 1.01, 0.2),
        xlim=(-0.01, 1.04),
        ylim=(-0.04, 0.02),
    )
    rows = sorted(
        (r for r in phase_work if r["k"] == 0.2), key=lambda r: r["h_lead_deg"]
    )
    angles = [r["h_lead_deg"] for r in rows]
    work = np.array([r["work"] for r in rows])
    for colour, mask in ((TEAL, work >= 0), (RUST, work <= 0)):
        phase.fill_between(
            angles, 0, work, where=mask, color=colour, alpha=0.12, interpolate=True
        )
    phase.plot(angles, [r["work_th"] for r in rows], color=MUTED, lw=1.8)
    phase.plot(angles, work, "o", mfc="white", color=INK, mew=1.1, ms=4)
    for angle, colour, marker in ((-90, RUST, "^"), (90, TEAL, "o")):
        value = work[angles.index(angle)]
        phase.plot(angle, value, marker, color=colour, ms=7)
        phase.annotate(
            f"{value:+.5f}".replace("-", "−"),
            xy=(angle, value),
            xytext=(0, 10 if value > 0 else -17),
            textcoords="offset points",
            ha="center",
            color=colour,
            backgroundcolor="white",
            weight="bold",
        )
    phase.set(
        xlabel="Phase of plunge relative to pitch  (°)",
        xticks=np.arange(-180, 181, 45),
        xlim=(-188, 188),
        ylim=(-0.028, 0.014),
    )
    _header(
        fig,
        freq,
        "How the timing of plunge changes the work",
        "Positive work transfers energy to the section   /   Pitch amplitude 2°   /   Plunge amplitude 3% chord   /   Theodorsen lines and discrete wake markers",
        0.92,
    )
    return fig


def plot_unsteady(sweep, cycles, phase_work, out):
    """Export three comparisons from the same periodic data used for the tables."""
    out.mkdir(parents=True, exist_ok=True)
    for name, fig in (
        ("response", _response(sweep)),
        ("hysteresis", _hysteresis(cycles)),
        ("work", _work(sweep, phase_work)),
    ):
        fig.savefig(out / f"{name}.png", dpi=160, facecolor="white")
        plt.close(fig)
