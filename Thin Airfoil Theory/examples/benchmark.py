"""Compare repeated assembly and basis reuse for the same 21 loads."""

from statistics import median
from time import perf_counter

import numpy as np

from airfoil_panel import LinearVortexPanelSolver, naca4_coords


def measure(fn, repeats=5):
    fn()
    seconds = []
    for _ in range(repeats):
        start = perf_counter()
        result = fn()
        seconds.append(perf_counter() - start)
    return median(seconds), result


def benchmark():
    angles = np.linspace(-5, 10, 21)
    print("Panels   Rebuild (ms)   Reuse (ms)   Speedup   Max |ΔCp|")
    for n in (40, 80, 160):
        coords = naca4_coords(0.02, 0.4, 0.12, n)
        rebuild, base = measure(
            lambda coords=coords: [
                LinearVortexPanelSolver(*coords).solve(a) for a in angles
            ]
        )
        reuse, cached = measure(
            lambda coords=coords: LinearVortexPanelSolver(*coords).solve_many(angles)
        )
        delta = max(np.max(np.abs(b.cp - c.cp)) for b, c in zip(base, cached))
        if not delta < 1e-11:
            raise AssertionError(f"Pressure mismatch {delta}")
        print(
            f"{2 * n:6} {1e3 * rebuild:14.2f} {1e3 * reuse:12.2f} {rebuild / reuse:8.2f}x {delta:10.2e}"
        )


if __name__ == "__main__":
    benchmark()
