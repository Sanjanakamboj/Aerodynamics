"""Run the trailing-edge comparison from the study directory."""

import csv
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike

from airfoil_panel import LinearVortexPanelSolver, naca4_coords

COUNTS = (80, 160, 320, 640, 1280)
CASES = {
    "Open gap": ("#bd4b1b", "s", "--"),
    "Gap sheet": ("#006b72", "o", "-"),
    "Sharp edge": ("#6559a6", "^", ":"),
}


def _upper_cp_98(x: ArrayLike, cp: ArrayLike) -> float:
    """Interpolate on the aft branch, clear of the cambered nose turn."""
    station = 0.98
    x_arr = np.asarray(x, dtype=float)
    cp_arr = np.asarray(cp, dtype=float)
    if x_arr.ndim != 1 or x_arr.shape != cp_arr.shape:
        raise ValueError("x and cp must be 1D arrays of equal length")
    if not (np.all(np.isfinite(x_arr)) and np.all(np.isfinite(cp_arr))):
        raise ValueError("x and cp must be finite")
    aft_idx = np.flatnonzero(x_arr >= 0.5)
    if aft_idx.size < 2:
        raise ValueError("fewer than two upper-surface points with x >= 0.5")
    start = int(aft_idx[0])
    x_aft = x_arr[start:]
    cp_aft = cp_arr[start:]
    if not np.all(np.diff(x_aft) > 0.0):
        raise ValueError("aft upper-surface x must be strictly increasing")
    if not (x_aft[0] <= station <= x_aft[-1]):
        raise ValueError(
            f"station {station} outside aft range [{x_aft[0]}, {x_aft[-1]}]"
        )
    return float(np.interp(station, x_aft, cp_aft))


def study():
    """Use identical finite-gap vertices for the first two boundary models."""
    rows = []
    for count in COUNTS:
        n = count // 2
        xy = naca4_coords(0.02, 0.4, 0.12, n)
        sharp = naca4_coords(0.02, 0.4, 0.12, n, sharp_te=True)
        for name in CASES:
            x, y = sharp if name == "Sharp edge" else xy
            solver = LinearVortexPanelSolver(x, y, bridge_te=name != "Open gap")
            r = solver.solve(5)
            # Use nominal side indices, not argmin(x), on a cambered section.
            station = _upper_cp_98(r.xm[n - 1 :: -1], r.cp[n - 1 :: -1])
            rows.append(
                {
                    "case": name,
                    "panels": count,
                    "gap": r.te_gap,
                    "gap_over_first_panel": r.te_gap / solver.L[0],
                    "cl_circ": r.cl_circ,
                    "cl_cp": r.cl_cp,
                    "cd_cp": r.cd_cp,
                    "cm_c4": r.cm_c4,
                    "endpoint_proxy": 1 - r.gamma[0] ** 2,
                    "upper_midpoint_cp": r.cp[0],
                    "lower_midpoint_cp": r.cp[-1],
                    "upper_cp_98": station,
                    "source_flux": r.source_flux,
                    "normal_residual": r.no_penetration_residual,
                    "kutta_residual": abs(r.gamma[0] + r.gamma[-1]),
                }
            )
    return rows


def plot_study(rows):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FormatStrFormatter, NullLocator

    fig, axes = plt.subplots(1, 3, figsize=(12, 4.25))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.72, bottom=0.18, wspace=0.34)
    fig.text(
        0.02, 0.923, "NACA 2412 at 5°", fontsize=16, weight="bold", color="#102b42"
    )
    fig.text(
        0.02, 0.851, "Mesh refinement with cosine spacing", fontsize=10, color="#486074"
    )
    for label, (colour, marker, style) in CASES.items():
        subset = [r for r in rows if r["case"] == label]
        for ax, field in zip(axes, ("cl_circ", "upper_midpoint_cp", "upper_cp_98")):
            ax.plot(
                COUNTS,
                [r[field] for r in subset],
                color=colour,
                marker=marker,
                lw=2,
                ls=style,
                ms=6,
                mfc="white",
                mew=1.6,
                label=label,
            )
    for ax, title in zip(
        axes,
        (
            "Lift from circulation",
            "Upper panel nearest the edge",
            "Upper surface at 98% chord",
        ),
    ):
        ax.set_title(
            title, fontsize=11, loc="left", weight="bold", color="#102b42", pad=11
        )
        ax.set_xscale("log", base=2)
        ax.set_xticks(COUNTS, labels=[str(n) for n in COUNTS])
        ax.set_xlabel("Total surface panels", fontsize=10, labelpad=8)
        ax.grid(axis="y", color="#dbe4e7", lw=0.8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#adbfc5")
        ax.tick_params(axis="both", length=0, pad=6, labelsize=9, colors="#34495e")
    axes[0].set_ylabel(r"$C_L$")
    axes[0].yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    axes[0].set_yticks([0.861, 0.862, 0.863, 0.864])
    axes[1].set_ylabel(r"$C_p$")
    axes[1].set_yscale("symlog", linthresh=1)
    axes[1].set_yticks([-100, -10, -1, 0, 1], labels=["−100", "−10", "−1", "0", "1"])
    axes[1].yaxis.set_minor_locator(NullLocator())
    axes[1].set_ylim(-140, 1.15)
    axes[2].set_ylabel(r"$C_p$")
    axes[2].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    axes[2].set_yticks([0.12, 0.13, 0.14, 0.15, 0.16, 0.17])
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper right",
        bbox_to_anchor=(0.985, 0.98),
        ncol=3,
        frameon=False,
        fontsize=10,
    )
    return fig


def plot_pressure(r):
    """Plot every panel midpoint on an equally panelled generated section."""
    import matplotlib.pyplot as plt

    n = len(r.cp) // 2
    fig, ax = plt.subplots(figsize=(8.4, 4.1), layout="constrained")
    ax.plot(r.xm[:n], r.cp[:n], lw=2.3, color="#006b72", label="Upper surface")
    ax.plot(r.xm[n:], r.cp[n:], lw=2.3, color="#b65325", label="Lower surface")
    ax.set(xlabel=r"Chord position $x/c$", ylabel=r"Pressure coefficient $C_p$")
    ax.invert_yaxis()
    ax.grid(color="#dbe4e7", lw=0.8)
    ax.set_title(
        f"NACA 2412   /   {r.alpha_deg:g}° incidence   /   {2 * n} panels",
        loc="left",
        weight="bold",
        color="#102b42",
        pad=12,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    return fig


def run_diagnostic(root: Path = Path(".")) -> None:
    import matplotlib.pyplot as plt

    rows = study()
    output = root / "results"
    output.mkdir(parents=True, exist_ok=True)
    with (output / "trailing_edge.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(
        "Panels  Case           CL circ    CL faces    TE proxy     Cp first     Cp 98%"
    )
    for r in rows:
        print(
            f"{r['panels']:6}  {r['case']:12} {r['cl_circ']:10.6f} {r['cl_cp']:10.6f}"
            f" {r['endpoint_proxy']:11.4f} {r['upper_midpoint_cp']:12.4f} {r['upper_cp_98']:10.5f}"
        )
    example = LinearVortexPanelSolver(*naca4_coords(0.02, 0.4, 0.12, 320)).solve(5.0)
    for fig, file in [
        (plot_study(rows), output / "trailing_edge.png"),
        (plot_pressure(example), root / "pressure.png"),
    ]:
        fig.savefig(file, dpi=160, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    run_diagnostic()
