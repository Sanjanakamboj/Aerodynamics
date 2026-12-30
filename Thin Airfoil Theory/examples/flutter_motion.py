"""Modal damping, free motion and work over a neutral pitch–plunge cycle."""

import numpy as np
from scipy.integrate import cumulative_trapezoid

from airfoil_panel.flutter import COEF, EPS, simulate_wagner, track_modes
from airfoil_panel.unsteady import theodorsen_loads


def _modal_projection(sec, V, s, q):
    """Eliminate the two wake states and project on the complex mode.

    For (s² M_eff + s D + K) q = F q, the imaginary part after multiplying
    by qᴴ separates structural and aerodynamic contributions to -Re(s)/|s|.
    Added mass is included only in M_eff. Positive damping removes energy.
    """
    a = sec.a
    mass = sec.M + np.array([[1, -a], [-a, 0.125 + a**2]]) / sec.mu
    transfer = 0.5 + COEF @ (EPS * V / (s + EPS * V))
    force = (
        V
        / sec.mu
        * (
            np.outer([-1, a - 0.5], [0, s])
            + 2 * transfer * np.outer([-1, a + 0.5], [s, V + (0.5 - a) * s])
        )
    )
    scale = 2 * abs(s) * np.vdot(q, mass @ q).real
    structure = np.vdot(q, sec.D @ q).real / scale
    fluid = -np.vdot(q, force @ q).imag / (s.imag * scale)
    if abs(structure + fluid + s.real / abs(s)) > 1e-10:
        raise ArithmeticError("Projected damping does not match the Wagner pole")
    return structure, fluid


def mode_rows(sec, wag, b, omega0):
    """Track the two oscillatory branches by their order at zero flow."""
    speeds = np.r_[np.linspace(0, 3.6, 181), wag.V, sec.v_divergence]
    track = track_modes(sec, np.unique(speeds[np.isfinite(speeds)]))
    rows = []
    for i, V in enumerate(track.V):
        for j, branch in enumerate(("low", "high")):
            s = track.eigvals[i, j]
            q = track.vectors[i, :, j]
            ratio = q[0] / q[1]
            structure, fluid = _modal_projection(sec, V, s, q)
            rows.append(
                {
                    "branch": branch,
                    "V": V,
                    "U_ms": V * b * omega0,
                    "freq_Hz": s.imag * omega0 / (2 * np.pi),
                    "growth_per_s": s.real * omega0,
                    "real_pole_per_s": track.max_real_root[i] * omega0,
                    "damping_pct": 100 * track.damping[i, j],
                    "structural_damping_pct": 100 * structure,
                    "aero_damping_pct": 100 * fluid,
                    "y_over_alpha": abs(ratio),
                    "phase_deg": np.angle(ratio, deg=True),
                }
            )
    return rows


def trace_rows(sec, wag, b, omega0):
    """Release the same 0.5° pitch displacement with zero rates and wake states."""
    tau = np.linspace(0, 80, 801)
    x0 = np.array([0, np.deg2rad(0.5), 0, 0, 0, 0])
    rows = []
    for regime, factor in (("below", 0.95), ("neutral", 1.0), ("above", 1.05)):
        V = factor * wag.V
        states = simulate_wagner(sec, V, x0, tau)
        rows.extend(
            {
                "regime": regime,
                "V": V,
                "U_ms": V * b * omega0,
                "time_s": t / omega0,
                "h_mm": 1000 * b * x[0],
                "alpha_deg": np.rad2deg(x[1]),
            }
            for t, x in zip(tau, states, strict=True)
        )
    return rows


def cycle_rows(sec, theo, b, omega0, rho):
    """Scale the Theodorsen mode to 1° pitch and integrate dimensional power."""
    amplitude = np.deg2rad(1.0)
    q = amplitude * theo.q / theo.q[1]
    # Phase 6 takes plunge in chords. Here y is plunge in semichords.
    loads = theodorsen_loads(theo.k, q[1], q[0] / 2, sec.p)
    phase = np.arange(361)
    omega = theo.omega * omega0
    time = np.deg2rad(phase) / omega
    rotation = np.exp(1j * np.deg2rad(phase))
    motion = q[:, None] * rotation
    y, alpha = motion.real
    rates = (1j * omega * motion).real
    cl = (loads["CL"] * rotation).real
    cm = (loads["Cm"] * rotation).real

    chord = 2 * b
    pressure = 0.5 * rho * (theo.V * b * omega0) ** 2
    mass = sec.mu * np.pi * rho * b**2
    pitch_power = pressure * chord**2 * cm * rates[1]
    plunge_power = -pressure * chord * cl * b * rates[0]
    loss_power = mass * b**2 * omega0 * np.sum(rates * (sec.D @ rates), axis=0)
    pitch, plunge, loss = cumulative_trapezoid(
        [pitch_power, plunge_power, loss_power], time, initial=0
    )
    work = pitch + plunge
    scale = mass * (b * omega0 * amplitude) ** 2
    if not np.allclose(
        [work[-1], loss[-1]],
        scale * np.array([theo.w_aero, theo.w_damp]),
        rtol=1e-9,
        atol=1e-10,
    ):
        raise ArithmeticError("Cycle power integration disagrees with the modal work")

    # Downward plunge is positive. Edge heights are positive upwards.
    h = b * y
    return [
        {
            "phase_deg": angle,
            "time_s": time[i],
            "alpha_deg": np.rad2deg(alpha[i]),
            "h_mm": 1000 * h[i],
            "LE_mm": 1000 * (-h[i] + chord * sec.p * alpha[i]),
            "TE_mm": 1000 * (-h[i] - chord * (1 - sec.p) * alpha[i]),
            "CL": cl[i],
            "Cm": cm[i],
            "work_pitch_Jm": pitch[i],
            "work_plunge_Jm": plunge[i],
            "work_aero_Jm": work[i],
            "work_loss_Jm": loss[i],
        }
        for i, angle in enumerate(phase)
    ]
