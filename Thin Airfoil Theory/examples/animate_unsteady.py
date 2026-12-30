"""One periodic pitch and plunge cycle with the linearised convected wake."""

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from PIL import Image

from examples.plot_validation import INK, MUTED, RUST, TEAL, _frame


def animate_wake(result, out_path):
    """Show the airfoil motion, signed sheet strength and simultaneous loads."""
    if result.k <= 0:
        raise ValueError("The wake animation requires a positive reduced frequency")

    fig = Figure(figsize=(10, 5.3), dpi=110)
    canvas = FigureCanvasAgg(fig)
    fig.text(
        0.025,
        0.926,
        "Wake shedding during pitch and plunge",
        size=16,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.025,
        0.87,
        f"k = {result.k:g}    /    Pivot at {result.p:.0%} chord    /    Positive plunge is down"
        "    /    Motion enlarged vertically    /    Wake fixed at y = 0",
        color=MUTED,
        size=10,
    )
    phase_label = fig.text(
        0.97, 0.924, "", color=TEAL, ha="right", weight="bold", size=14
    )
    ax = fig.add_axes((0.091, 0.543, 0.875, 0.2))
    _frame(ax)
    ax.set(xlabel="$x/c$", ylabel="$y/c$", xlim=(-0.12, 8.12))
    extent = max(
        0.05,
        abs(result.H - result.p * result.A),
        abs(result.H + (1 - result.p) * result.A),
    )
    ax.set(ylim=(-1.4 * extent, 1.4 * extent), yticks=[-0.05, 0, 0.05])
    ax.plot([0, 1], [0, 0], color=MUTED, ls="--", lw=1)
    (plate,) = ax.plot([], [], lw=3, color=INK, solid_capstyle="round")
    (pivot,) = ax.plot([], [], "o", ms=7, mec="white", mfc=INK)
    pose = fig.text(0.091, 0.79, "", color=INK, fontsize=10, weight="bold")

    # Each strip has width U dt / c. Its age sets its phase delay, while
    # the sheet stays on the mean chord line in the linear problem.
    age = np.arange(int(np.ceil(7 / result.dt)))
    strength = result.shed / result.dt * np.exp(-2j * np.pi * age / result.M)
    peak = max(abs(result.shed / result.dt), 1e-12)
    sheet = ax.imshow(
        strength.real[None, :],
        interpolation="nearest",
        aspect="auto",
        extent=(1, 1 + len(age) * result.dt, -0.18 * extent, 0.18 * extent),
        vmin=-peak,
        vmax=peak,
        zorder=2,
        cmap=LinearSegmentedColormap.from_list("wake", [RUST, "#eef3f5", TEAL]),
    )
    fig.text(0.438, 0.79, "Wake strength  $\\gamma_w/U$", color=MUTED, size=10)
    scale = fig.colorbar(
        sheet,
        cax=fig.add_axes((0.72, 0.795, 0.224, 0.021)),
        orientation="horizontal",
        ticks=(-peak, 0, peak),
        format="%.3g",
    )
    scale.ax.tick_params(length=0, labelsize=9, colors=MUTED)
    scale.outline.set_visible(False)

    traces = []
    theta = np.linspace(0, 360, 361)
    for left, title, value, color in (
        (0.091, r"Bound circulation  $\Gamma/(Uc)$", result.G, TEAL),
        (0.588, r"Lift coefficient  $C_L$", result.CL, RUST),
    ):
        panel = fig.add_axes((left, 0.114, 0.378, 0.218))
        _frame(panel, title)
        panel.set(xlim=(0, 360), xticks=np.arange(0, 361, 90), xlabel="Phase (°)")
        panel.margins(y=0.13)
        panel.plot(
            theta, (value * np.exp(1j * np.deg2rad(theta))).real, color=color, lw=2
        )
        cursor = panel.axvline(0, color=MUTED, lw=1, alpha=0.65)
        (dot,) = panel.plot([], [], "o", color=color, mec="white", ms=8, clip_on=False)
        traces.append((value, cursor, dot))

    frames = []
    for degrees in np.arange(64) * 360 / 64:
        phase = np.exp(1j * np.deg2rad(degrees))
        alpha, h = (result.A * phase).real, (result.H * phase).real
        plate.set_data([0, 1], [-h + result.p * alpha, -h - (1 - result.p) * alpha])
        pivot.set_data([result.p], [-h])
        pose.set_text(
            f"Pitch {np.rad2deg(alpha):+z.2f}°      Plunge {100 * h:+z.2f}% chord"
        )
        phase_label.set_text(f"Phase  {degrees:.1f}°")
        sheet.set_data((strength * phase).real[None, :])
        for value, cursor, dot in traces:
            cursor.set_xdata([degrees, degrees])
            dot.set_data([degrees], [(value * phase).real])
        canvas.draw()
        image = Image.fromarray(np.asarray(canvas.buffer_rgba())).convert("RGB")
        # Reuse a palette so static labels never flicker between frames.
        if not frames:
            palette = image.quantize(colors=256)
        frames.append(image.quantize(palette=palette, dither=Image.Dither.NONE))
    frames[0].save(
        out_path, save_all=True, append_images=frames[1:], duration=70, loop=0
    )
