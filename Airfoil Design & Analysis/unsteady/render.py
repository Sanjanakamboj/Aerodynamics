"""Render synchronized SU2 vorticity and force histories in freestream axes."""

import os
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.animation import FFMpegWriter
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from . import ANGLES, ONSET_ANGLES, QUARTER_ANGLES, QUARTER_WINDOWS

PAPER = "#0d1725"
INK = "#f1f6fc"
MUTED = "#adc1d4"
LIMIT = 24
# Use the same signed scale at every angle. Saturation preserves the low
# vorticity wake even when the boundary layer has very large gradients.
VORTICITY = mpl.colors.LinearSegmentedColormap.from_list(
    "wake",
    [
        ((value + LIMIT) / (2 * LIMIT), color)
        for value, color in [
            (-24, "#cbfcff"),
            (-12, "#19dafa"),
            (-5, "#0871e0"),
            (-1, "#17375f"),
            (0, "#050c18"),
            (1, "#4d2434"),
            (5, "#ed4043"),
            (12, "#ff982c"),
            (24, "#fff3ac"),
        ]
    ],
    N=1025,
)


def _field(fig, x, y, first, body):
    ax = fig.add_axes([0, 0.227, 1, 0.655], facecolor="#050c18")
    dx, dy = (x[1] - x[0]) / 2, (y[1] - y[0]) / 2
    image = ax.imshow(
        first,
        origin="lower",
        extent=(x[0] - dx, x[-1] + dx, y[0] - dy, y[-1] + dy),
        cmap=VORTICITY,
        vmin=-LIMIT,
        vmax=LIMIT,
        interpolation="bilinear",
        interpolation_stage="rgba",
        aspect="equal",
    )
    ax.fill(*body.T, facecolor=INK, edgecolor="#0c1a2a", linewidth=0.9)
    ax.set_axis_off()
    ax.annotate(
        r"$U_\infty$",
        xy=(0.112, 0.91),
        xytext=(0.031, 0.91),
        xycoords="axes fraction",
        color=MUTED,
        fontsize=13,
        va="center",
        arrowprops={"arrowstyle": "->", "color": MUTED, "lw": 1.5},
    )
    x0, y0 = x[0] + 0.03 * np.ptp(x), y[0] + 0.06 * np.ptp(y)
    ax.plot([x0, x0 + 0.5], [y0, y0], "|-", color=MUTED, markersize=6, lw=1)
    ax.annotate(
        "0.5 c",
        (x0 + 0.25, y0),
        xytext=(0, 6),
        textcoords="offset points",
        ha="center",
        color=MUTED,
    )
    cax = fig.add_axes([0.37, 0.936, 0.31, 0.012])
    bar = fig.colorbar(
        image, cax=cax, orientation="horizontal", ticks=[-24, -12, 0, 12, 24]
    )
    bar.outline.set_visible(False)
    cax.tick_params(length=0, colors=MUTED, labelsize=10, pad=5)
    cax.set_title(
        r"Spanwise vorticity    $\omega_z\,c/U_\infty$", color=INK, fontsize=12
    )
    return image


def _trace(fig, left, t, series, name, color, span):
    # Do not magnify tiny changes in a nearly steady force signal.
    low, high = np.min(series), np.max(series)
    half = max(span, high - low) * 0.62
    mid = (high + low) / 2
    ax = fig.add_axes([left, 0.057, 0.399, 0.114], facecolor=PAPER)
    ax.set(xlim=(t[0], t[-1]), ylim=(mid - half, mid + half))
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.tick_params(colors=MUTED, length=0, pad=6, labelsize=10)
    ax.spines[:].set_visible(False)
    ax.grid(color="#263549", lw=0.65)
    ax.set_title(name, color=color, loc="left", fontsize=12, pad=8)
    value = ax.set_title(
        "", color=INK, loc="right", fontsize=13, pad=8, fontfamily="DejaVu Sans Mono"
    )
    ax.text(1.045, -0.19, r"$t^*$", transform=ax.transAxes, color=MUTED, fontsize=11)
    ax.plot(t, series, color=color, lw=1.5)
    cursor = ax.axvline(t[0], lw=1, color=INK, alpha=0.7)
    (point,) = ax.plot([], [], "o", color=INK, markersize=6, clip_on=False)

    def update(now):
        v = np.interp(now, t, series)
        value.set_text(f"{v:.4f}")
        cursor.set_xdata([now, now])
        point.set_data([now], [v])

    return update


def render(
    out: Path, angle: float, x, y, omega, times, body, history, *, model="sst"
) -> None:
    """Write the measured post-startup frames, one snapshot per video frame."""
    times = np.asarray(times)
    if len(times) < 2 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError("Expected increasing physical frame times")
    if omega.shape != (len(times), len(y), len(x)):
        raise ValueError("Vorticity field and time or coordinate axes disagree")
    t = history.time.to_numpy()
    if (
        len(t) < 2
        or not np.isfinite(t).all()
        or t[0] > times[0] + 1e-8
        or t[-1] < times[-1] - 1e-8
        or np.any(np.diff(t) <= 0)
    ):
        raise ValueError("Force history does not cover the animation")
    late = history[(t >= times[0] - 1e-8) & (t <= times[-1] + 1e-8)]
    if len(late) < 2 or not np.isfinite(late[["CL", "CD"]]).all().all():
        raise ValueError("Missing or invalid force data")
    t = late.time.to_numpy()

    fig = Figure(figsize=(12.8, 7.2), dpi=100, facecolor=PAPER)
    fig.text(
        0.031,
        0.943,
        f"RC 596    /    {angle:g}°",
        fontsize=20,
        color=INK,
        fontweight="bold",
    )
    label = "SST + LM" if model == "lm" else "SST"
    fig.text(
        0.031,
        0.902,
        f"Re 200,000    •    2D URANS    •    {label}",
        color=MUTED,
        fontsize=11,
    )
    clock = fig.text(
        0.969,
        0.943,
        "",
        ha="right",
        color=INK,
        fontsize=19,
        fontfamily="DejaVu Sans Mono",
    )
    fig.text(0.969, 0.902, r"$t^*=tU_\infty/c$", ha="right", color=MUTED, fontsize=12)
    image = _field(fig, x, y, omega[0], body)
    lift = _trace(fig, 0.066, t, late.CL.to_numpy(), r"Lift   $C_L$", "#65d7fb", 0.02)
    drag = _trace(fig, 0.546, t, late.CD.to_numpy(), r"Drag   $C_D$", "#ffb672", 0.004)

    out.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({"animation.ffmpeg_path": os.getenv("FFMPEG", "ffmpeg")}):
        writer = FFMpegWriter(
            fps=24,
            codec="libx264",
            extra_args=["-pix_fmt", "yuv420p", "-crf", "16", "-movflags", "+faststart"],
        )
        with writer.saving(fig, str(out / "wake.mp4"), dpi=100):
            for index, now in enumerate(times):
                image.set_data(omega[index])
                clock.set_text(f"t* {now:6.2f}")
                lift(now)
                drag(now)
                writer.grab_frame()
                if index == len(times) * 3 // 4:
                    fig.savefig(out / "preview.png", dpi=100)


def comparison_movie(root, angles=ANGLES, *, model="sst"):
    """Arrange time-aligned vorticity panels with one shared scale and clock."""
    label = "SST + LM" if model == "lm" else "SST"
    angles = tuple(angles)
    if angles == QUARTER_ANGLES:
        lift, wake = QUARTER_WINDOWS
        _comparison_panel(root, lift, "comparison-lift.mp4", label)
        _comparison_panel(root, wake, "comparison-wake.mp4", label)
    elif angles == ONSET_ANGLES:
        groups = (angles[:9], angles[9:15], angles[15:])
        for index, group in enumerate(groups, 1):
            _comparison_panel(root, group, f"comparison-{index}.mp4", label)
    else:
        _comparison_panel(root, angles, "comparison.mp4", label)


def _comparison_panel(root, angles, filename, label):
    import subprocess

    # The crops follow the 1280 x 720 layout in render(). Use only one copy
    # of its legend and clock, and leave force plots in the detailed movies.
    cmd = [os.getenv("FFMPEG", "ffmpeg"), "-v", "error", "-nostdin", "-y"]
    font = Path(mpl.get_data_path()) / "fonts/ttf/DejaVuSans-Bold.ttf"
    graph = [
        "[0:v]split=3[frame0][hdr][timer]",
        "[hdr]crop=432:82:456:0[legend]",
        "[timer]crop=204:82:1076:0[clock]",
        (
            f"[legend]pad=636:82:204:0:0x0d1725,drawtext=fontfile={font}:text=RC 596:fontsize=28:fontcolor=white:x=25:y=12,"
            f"drawtext=fontfile={font}:text=Re 200\\,000   {label}:fontsize=15:fontcolor=0xadc1d4:x=9:y=50[title]"
        ),
        "[title][clock]hstack[head]",
    ]
    # Keep the longest label (e.g. 16.75°) inside the 96-pixel gutter.
    size = 21 if any(a % 1 for a in angles) else 30
    for index, angle in enumerate(angles):
        cmd.extend(["-threads", "1", "-i", str(root / f"a{angle:g}" / "wake.mp4")])
        source = f"[{index}:v]" if index else "[frame0]"
        graph.append(
            f"{source}crop=1200:472:40:84,scale=744:292:flags=lanczos,pad=840:296:96:2:0x0d1725,"
            f"drawtext=fontfile={font}:text={angle:g}°:fontcolor=white:fontsize={size}:x=(96-tw)/2:y=(h-th)/2[r{index}]"
        )
    if len(angles) in (6, 9):
        rows = len(angles) // 3
        graph.append("[head]pad=2520:82:840:0:0x0d1725[top]")
        for row in range(rows):
            tiles = "".join(f"[r{3 * row + col}]" for col in range(3))
            graph.append(f"{tiles}hstack=inputs=3:shortest=1[row{row}]")
        stack = "".join(f"[row{row}]" for row in range(rows))
        graph.append(
            f"[top]{stack}vstack=inputs={rows + 1}:shortest=1,format=yuv420p[out]"
        )
    else:
        tiles = "".join(f"[r{i}]" for i in range(len(angles)))
        graph.append(
            f"[head]{tiles}vstack=inputs={len(angles) + 1}:shortest=1,format=yuv420p[out]"
        )
    subprocess.run(
        [
            *cmd,
            "-filter_complex_threads",
            "2",
            "-filter_complex",
            ";".join(graph),
            "-map",
            "[out]",
            "-an",
            "-c:v",
            "libx264",
            "-crf",
            "16",
            "-preset",
            "fast",
            "-threads",
            "3",
            "-movflags",
            "+faststart",
            str(root / filename),
        ],
        check=True,
    )
