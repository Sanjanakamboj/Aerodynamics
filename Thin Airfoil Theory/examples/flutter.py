"""Rebuild the two-DOF stability study with python -m examples.flutter."""

from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from airfoil_panel.flutter import (
    Section,
    continued_pole,
    scan_neutral,
    solve_neutral_flutter,
    wagner_flutter,
)
from examples.flutter_motion import cycle_rows, mode_rows, trace_rows
from examples.verify_panel import write_csv

B, OMEGA0, RHO = 0.75, 40.0, 1.225
SPEED = B * OMEGA0
FREQ = OMEGA0 / (2 * np.pi)
# Peters six-state comparison reported in the AeroBeams HP-1 example.
PETERS_REF = (2.165, 0.6545)
HP = Section(p=0.4, cg=0.45, zeta=0.0)
P_GRID = np.arange(28, 46) / 100
KT_GRID = np.arange(5, 16) / 10


def _boundary(sec, result):
    """Dimensional conversion for this illustrative section only."""
    return {
        "V": result.V,
        "Omega": result.omega,
        "k": result.k,
        "U_flutter": SPEED * result.V,
        "U_divergence": SPEED * sec.v_divergence,
        "U_first": SPEED * min(result.V, sec.v_divergence),
        "first": "flutter" if result.V < sec.v_divergence else "divergence",
        "freq_Hz": FREQ * result.omega,
        "pressure_Pa": 0.5 * RHO * (SPEED * result.V) ** 2,
        "y_over_alpha_re": result.q[0].real,
        "y_over_alpha_im": result.q[0].imag,
        "phase_deg": np.angle(result.q[0], deg=True),
        "residual": result.residual,
    }


def _neutral_models(sec):
    wag = wagner_flutter(sec)
    if wag is None:
        raise ArithmeticError("expected a pre-divergence Wagner crossing")
    # Compare the six-state solution with an independent elimination of the lags.
    harm = solve_neutral_flutter(sec, (wag.V, wag.omega), "wagner")
    if (
        max(abs(harm.V - wag.V), abs(harm.omega - wag.omega), abs(harm.q[0] - wag.q[0]))
        > 1e-9
    ):
        raise ArithmeticError("inconsistent Wagner solutions")
    theo = scan_neutral(sec)
    discrete = solve_neutral_flutter(
        sec, (theo.V, theo.omega), "discrete", N=512, M=1024
    )
    if (
        abs(discrete.V / theo.V - 1) > 0.001
        or abs(discrete.omega / theo.omega - 1) > 0.001
    ):
        raise ArithmeticError(
            "discrete wake failed the neutral speed or frequency check"
        )
    return wag, (theo, discrete, harm)


def run_benchmark():
    """Keep the dimensionless literature case separate from the design study."""
    _, results = _neutral_models(HP)
    rows = []
    for result in results:
        rows.append(
            {
                "model": result.method,
                "V": result.V,
                "Omega": result.omega,
                "V_peters": PETERS_REF[0],
                "Omega_peters": PETERS_REF[1],
                "V_difference_pct": 100 * (result.V / PETERS_REF[0] - 1),
                "Omega_difference_pct": 100 * (result.omega / PETERS_REF[1] - 1),
                "k": result.k,
                "V_divergence": HP.v_divergence,
                "residual": result.residual,
            }
        )
    return rows


def _design(sec):
    r = scan_neutral(sec)
    finer = scan_neutral(sec, n=481)
    delta = abs(r.V - finer.V)
    if delta > 1e-8 or abs(r.omega - finer.omega) > 1e-8:
        raise ArithmeticError("neutral point changed on scan refinement")
    # Check the direction of crossing with a complex-frequency solve.
    left, right = (
        continued_pole(sec, r.V * factor, 1j * r.omega) for factor in (0.999, 1.001)
    )
    if not left.real < 0 < right.real:
        raise ArithmeticError("oscillatory crossing is not a loss of damping")
    return {
        **_boundary(sec, r),
        "scan_delta_V": delta,
        "growth_left": left.real,
        "growth_right": right.real,
    }


def design_tables(sec):
    grids = {
        "p": np.arange(56, 91) / 200,
        "cg": np.arange(64, 97) / 200,
        "kt": np.arange(10, 31) / 20,
        "sigma": np.arange(30, 51) / 100,
        "zeta": np.arange(21) / 1000,
    }
    sensitivity = [
        {"parameter": name, "value": v, **_design(replace(sec, **{name: v}))}
        for name, values in grids.items()
        for v in values
    ]
    envelope = [
        {"p": p, "kt": kt, **_design(replace(sec, p=p, kt=kt))}
        for p in P_GRID
        for kt in KT_GRID
    ]
    return sensitivity, envelope


def transitions(sec, wag, theo):
    def difference(v, name):
        varied = replace(sec, **{name: v})
        return scan_neutral(varied).V - varied.v_divergence

    p = brentq(difference, 0.4, 0.42, args=("p",))
    cg = brentq(difference, 0.34, 0.35, args=("cg",))
    return {
        "U_wagner": SPEED * wag.V,
        "U_theodorsen": SPEED * theo.V,
        "U_divergence": SPEED * sec.v_divergence,
        "p_switch": p,
        "U_switch": SPEED * replace(sec, p=p).v_divergence,
        "cg_switch": cg,
    }


def mesh_study(sec, theo):
    # One common fine point closes both the space and time studies.
    meshes = [(n, 1024) for n in (64, 128, 256, 512)] + [
        (512, m) for m in (64, 128, 256, 512)
    ]
    rows = []
    for N, M in meshes:
        r = solve_neutral_flutter(sec, (theo.V, theo.omega), "discrete", N=N, M=M)
        rows.append(
            {
                "N": N,
                "M": M,
                **_boundary(sec, r),
                "V_difference_pct": 100 * (r.V / theo.V - 1),
                "Omega_difference_pct": 100 * (r.omega / theo.omega - 1),
            }
        )
    return rows


def design_checks(sec):
    """Re-solve selected design points with the numerical wake."""
    rows = []
    for parameter, value in (
        ("cg", 0.35),
        ("cg", 0.34),
        ("p", 0.4),
        ("p", 0.42),
        ("kt", 1.25),
        ("sigma", 0.50),
        ("zeta", 0.02),
    ):
        model = replace(sec, **{parameter: value})
        ref = scan_neutral(model)
        r = solve_neutral_flutter(model, (ref.V, ref.omega), "discrete", N=512, M=1024)
        if (ref.V < model.v_divergence) != (r.V < model.v_divergence):
            raise ArithmeticError(
                "first instability changed in the discrete-wake check"
            )
        rows.append(
            {
                "parameter": parameter,
                "value": value,
                "U_theodorsen": ref.V * SPEED,
                "V_difference_pct": 100 * (r.V / ref.V - 1),
                **_boundary(model, r),
            }
        )
    return rows


def pole_rows(sec, theo):
    rows = []
    for factor in np.arange(95, 106) / 100:
        V = factor * theo.V
        s = continued_pole(sec, V, 1j * theo.omega)
        rows.append(
            {
                "speed_fraction": factor,
                "V": V,
                "U_ms": V * SPEED,
                "freq_Hz": s.imag * FREQ,
                "growth_per_s": s.real * OMEGA0,
                "damping_pct": -100 * s.real / abs(s),
            }
        )
    if (
        not rows[0]["growth_per_s"] < 0 < rows[-1]["growth_per_s"]
        or abs(rows[5]["growth_per_s"]) > 1e-8
    ):
        raise ArithmeticError("failed to bracket the neutral pole")
    return rows


def tables(sec):
    wag, results = _neutral_models(sec)
    theo = results[0]
    mass = sec.mu * np.pi * RHO * B**2
    energy = mass * SPEED**2 * np.deg2rad(1) ** 2
    boundaries = []
    for result in results:
        if abs(result.w_aero - result.w_damp) > 1e-9:
            raise ArithmeticError("unbalanced neutral mode")
        boundaries.append(
            {
                "model": result.method,
                **_boundary(sec, result),
                "work_aero_Jm": energy * result.w_aero,
                "work_loss_Jm": energy * result.w_damp,
            }
        )
    dry, shapes = sec.dry_modes()
    dry_rows = [
        {
            "branch": branch,
            "Omega": dry[j],
            "freq_Hz": dry[j] * FREQ,
            "y_over_alpha": shapes[0, j] / shapes[1, j],
        }
        for j, branch in enumerate(("low", "high"))
    ]
    sensitivity, envelope = design_tables(sec)
    return {
        "section": [
            {
                **asdict(sec),
                "b_m": B,
                "omega0_rad_s": OMEGA0,
                "rho_kg_m3": RHO,
                "mass_kg_m": mass,
                "inertia_EA_kg_m": mass * B**2 * sec.r2,
                "Kh_N_m2": sec.K[0, 0] * mass * OMEGA0**2,
                "Kalpha_N_rad": sec.K[1, 1] * mass * SPEED**2,
            }
        ],
        "dry_modes": dry_rows,
        "boundaries": boundaries,
        "benchmark": run_benchmark(),
        "refinement": mesh_study(sec, theo),
        "design_checks": design_checks(sec),
        "poles": pole_rows(sec, theo),
        "modes": mode_rows(sec, wag, B, OMEGA0),
        "traces": trace_rows(sec, wag, B, OMEGA0),
        "cycle": cycle_rows(sec, theo, B, OMEGA0, RHO),
        "sensitivity": sensitivity,
        "envelope": envelope,
        "transition": [transitions(sec, wag, theo)],
    }


def run(out=Path("results/flutter")):
    from examples.plot_flutter import plot_flutter

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data = tables(Section())
    for name, rows in data.items():
        if any(
            not np.isfinite(v)
            for row in rows
            for v in row.values()
            if not isinstance(v, str)
        ):
            raise ArithmeticError(f"nonfinite data in {name}")
        write_csv(out / (name + ".csv"), rows)
    transition = data["transition"][0]
    plot_flutter(
        out,
        data["modes"],
        data["traces"],
        data["sensitivity"],
        data["envelope"],
        data["cycle"],
        transition,
    )
    print("Critical speeds and transitions", transition)
    print("Total data rows", sum(map(len, data.values())))


if __name__ == "__main__":
    run()
