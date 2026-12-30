"""Rebuild the unsteady flat-plate study with python -m examples.unsteady."""

from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from airfoil_panel.unsteady import (
    HarmonicResult,
    cycle_work,
    solve_harmonic,
    solve_time_march,
    theodorsen_loads,
)
from examples.verify_panel import write_csv

N_BOUND, STEPS = 512, 1024
K_SWEEP = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0)
A_REF, H_REF, PIVOT = float(np.deg2rad(2.0)), 0.03, 0.35
CASES: dict[str, tuple[complex, complex]] = {
    "pitch": (A_REF, 0.0),
    "plunge": (0.0, H_REF),
    "comb_h_lead90": (A_REF, 1j * H_REF),
    "comb_h_lag90": (A_REF, -1j * H_REF),
}


def wrap_deg(deg: float) -> float:
    return float(((deg + 180.0) % 360.0) - 180.0)


def extract_phasor(y: np.ndarray, tau: np.ndarray, k: float, M: int) -> complex:
    return complex(2.0 / M * np.sum(y[-M:] * np.exp(-2j * k * tau[-M:])))


def _parts(name, z):
    return {name + "_re": z.real, name + "_im": z.imag}


def _metrics(name, numerical, reference, ref="th"):
    label = name + "_" + ref
    phase = wrap_deg(np.angle(numerical, deg=True))
    ref_phase = wrap_deg(np.angle(reference, deg=True))
    error = abs(numerical - reference)
    return {
        **_parts(name, numerical),
        **_parts(label, reference),
        name + "_amp": abs(numerical),
        label + "_amp": abs(reference),
        name + "_deg": phase,
        label + "_deg": ref_phase,
        name + "_ddeg": wrap_deg(phase - ref_phase),
        name + "_abs_err": error,
        name + "_rel_err": error / abs(reference),
    }


def compare_harmonic(case: str, num: HarmonicResult):
    """Complex load errors, retaining the reference decomposition separately."""
    th = theodorsen_loads(num.k, num.A, num.H, num.p)
    row = {
        "case": case,
        "k": num.k,
        "p": num.p,
        "N": num.N,
        "M": num.M,
        "dt": num.dt,
        **_parts("A_rad", num.A),
        **_parts("H_over_c", num.H),
        **_parts("G", num.G),
        **_parts("shed", num.shed),
        **_metrics("CL", num.CL, th["CL"]),
        **_metrics("Cm", num.Cm, th["Cm"]),
        "work": num.work,
        "work_th": th["work"],
        "work_err": abs(num.work - th["work"]),
    }
    for key in ("C", "CLc", "CLnc", "Cmc", "Cmnc"):
        row.update(_parts(key + "_th", th[key]))
    return row


def cycle_rows(case, num):
    """One period of each harmonic response without duplicating the endpoint."""
    for phase in np.arange(128) * 360 / 128:
        e = np.exp(1j * np.deg2rad(phase))
        yield {
            "case": case,
            "k": num.k,
            "phase_deg": phase,
            "alpha_deg": np.rad2deg((num.A * e).real),
            "h_over_c": (num.H * e).real,
            "CL": (num.CL * e).real,
            "Cm": (num.Cm * e).real,
            "G": (num.G * e).real,
            "shed_per_step": (num.shed * e).real,
            "power": (num.Cm * e).real * (2j * num.k * num.A * e).real
            - (num.CL * e).real * (2j * num.k * num.H * e).real,
        }


def strip_rows(case, num):
    strips = num.strips
    for i, (left, right) in enumerate(
        zip(strips["edges"][:-1], strips["edges"][1:], strict=True)
    ):
        yield {
            "case": case,
            "k": num.k,
            "x_left": left,
            "x_right": right,
            **_parts("delta_Cp", strips["dCp"][i]),
            **_parts("dCL", strips["dL"][i]),
            **_parts("dCm", strips["dCm"][i]),
        }


def phase_rows(k, pitch, plunge):
    # Superpose the complex loads first. Work is quadratic in the motion.
    for lead in range(-180, 181, 15):
        ratio = np.exp(1j * np.deg2rad(lead))
        H = ratio * plunge.H
        CL = pitch.CL + ratio * plunge.CL
        Cm = pitch.Cm + ratio * plunge.Cm
        yield {
            "k": k,
            "h_lead_deg": lead,
            "work_pitch": cycle_work(0, Cm, pitch.A, 0),
            "work_plunge": cycle_work(CL, 0, 0, H),
            "work": cycle_work(CL, Cm, pitch.A, H),
            "work_th": theodorsen_loads(k, pitch.A, H, PIVOT)["work"],
        }


def work_reversal():
    """Zero aerodynamic work along one prescribed path, with a fixed phase."""
    A, H = CASES["comb_h_lead90"]

    def balance(k):
        return solve_harmonic(k, A, H, PIVOT, N_BOUND, STEPS).work

    def reference(k):
        return theodorsen_loads(k, A, H, PIVOT)["work"]

    return {
        "case": "comb_h_lead90",
        "k_lower": 0.5,
        "k_upper": 0.75,
        "k_zero": brentq(balance, 0.5, 0.75),
        "k_zero_th": brentq(reference, 0.5, 0.75),
    }


def run_refinement():
    """Vary one resolution at a time at k=0.5 and k=1."""
    grids = [("bound", n, STEPS) for n in (64, 128, 256, 512)]
    grids += [("wake", N_BOUND, m) for m in (64, 128, 256, 512, 1024)]
    for k in (0.5, 1.0):
        for axis, N, M in grids:
            for case, (A, H) in CASES.items():
                num = solve_harmonic(k, A, H, PIVOT, N, M)
                yield {"refined": axis, **compare_harmonic(case, num)}


def ramped_pitch(tau, k):
    """Apply a half-cosine envelope for two periods, including its rate."""
    theta = 2 * k * tau
    cycles = theta / (2 * np.pi)
    ramp_angle = np.pi * np.minimum(cycles / 2, 1.0)
    envelope = 0.5 * (1 - np.cos(ramp_angle))
    # ramp_angle = k*tau/2 until the end of the second cycle.
    rate = np.where(cycles < 2, k / 4 * np.sin(ramp_angle), 0.0)
    alpha = A_REF * envelope * np.cos(theta)
    alpha_dot = A_REF * (rate * np.cos(theta) - 2 * k * envelope * np.sin(theta))
    return alpha, alpha_dot


def run_startup_study(k=0.5, N=128, M=512, n_cycles=10):
    """Start pure pitch from rest and compare its harmonics cycle by cycle."""
    dt = np.pi / (k * M)
    steps = np.arange(n_cycles * M + 1)
    cycles = steps / M
    alpha, alpha_dot = ramped_pitch(steps * dt, k)
    tm = solve_time_march(alpha, alpha_dot, np.zeros_like(alpha), dt, PIVOT, N)
    per = solve_harmonic(k, A_REF, 0, PIVOT, N, M)
    th = theodorsen_loads(k, A_REF, 0, PIVOT)
    rows = []
    for c in range(1, n_cycles + 1):
        # Drop the repeated phase at the end, avoiding the one-sided derivative.
        sl = slice((c - 1) * M, c * M)
        cl = extract_phasor(tm.CL[sl], tm.tau[sl], k, M)
        cm = extract_phasor(tm.Cm[sl], tm.tau[sl], k, M)
        rows.append(
            {
                "cycle": c,
                "k": k,
                "N": N,
                "M": M,
                **_metrics("CL", cl, per.CL, "periodic"),
                **_metrics("Cm", cm, per.Cm, "periodic"),
                "CL_vs_theory": abs(cl - th["CL"]),
                "Cm_vs_theory": abs(cm - th["Cm"]),
                "max_kelvin": np.abs(tm.kelvin_residual[sl]).max(),
            }
        )
    history = [
        {
            "tau": t,
            "cycles": cycles[i],
            "alpha_deg": np.rad2deg(alpha[i]),
            "G": tm.G[i],
            "shed": tm.shed[i],
            "kelvin": tm.kelvin_residual[i],
            "CL": tm.CL[i],
            "Cm": tm.Cm[i],
        }
        for i, t in enumerate(tm.tau)
    ]
    return rows, history


def wake_rows(num):
    """One wavelength downstream at phase zero. Each strength is per unit length."""
    for age in range(num.M):
        shed = num.shed * np.exp(-2j * np.pi * age / num.M)
        yield {
            "case": "comb_h_lead90",
            "k": num.k,
            "age_steps": age,
            "x_left": 1 + age * num.dt,
            "x_right": 1 + (age + 1) * num.dt,
            **_parts("strength", shed / num.dt),
        }


def run(out=Path("results/unsteady")):
    from examples.animate_unsteady import animate_wake
    from examples.plot_unsteady import plot_unsteady

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    sweep, cycles, phase_work, strips = [], [], [], []
    for k in K_SWEEP:
        results = {
            case: solve_harmonic(k, A, H, PIVOT, N_BOUND, STEPS)
            for case, (A, H) in CASES.items()
        }
        for case, result in results.items():
            sweep.append(compare_harmonic(case, result))
            cycles.extend(cycle_rows(case, result))
            strips.extend(strip_rows(case, result))
        phase_work.extend(phase_rows(k, results["pitch"], results["plunge"]))
        if k == 0.5:
            wake = results["comb_h_lead90"]
    startup_cycles, history = run_startup_study()
    reversal = work_reversal()
    tables = {
        "response": sweep,
        "cycles": cycles,
        "strips": strips,
        "phase_work": phase_work,
        "refinement": list(run_refinement()),
        "startup": history,
        "startup_cycles": startup_cycles,
        "wake": list(wake_rows(wake)),
        "work_reversal": [reversal],
    }
    # Keep the full sweep under regression checks in the reproduction job.
    for key, limit in (
        ("CL_rel_err", 0.0015),
        ("Cm_rel_err", 0.008),
        ("CL_ddeg", 0.05),
        ("Cm_ddeg", 0.4),
        ("work_err", 0.000035),
    ):
        if not all(abs(row[key]) < limit for row in sweep):
            raise ArithmeticError(f"Unexpected {key} in harmonic sweep")
    if not all(abs(row["kelvin"]) < 1e-12 for row in history):
        raise ArithmeticError("Start-up circulation failed to close")
    if not all(startup_cycles[-1][key] < 5e-5 for key in ("CL_rel_err", "Cm_rel_err")):
        raise ArithmeticError("Final start-up cycle differs from periodic loads")
    for name, rows in tables.items():
        write_csv(out / (name + ".csv"), rows)
    plot_unsteady(sweep, cycles, phase_work, out)
    animate_wake(wake, out / "wake.gif")
    for label in ("CL", "Cm"):
        print(
            label,
            "maximum relative complex error",
            max(r[label + "_rel_err"] for r in sweep),
        )
    print("Peak Kelvin residual", max(abs(r["kelvin"]) for r in history))
    print("Work reversal", reversal)


if __name__ == "__main__":
    run()
