"""Checks for signed unsteady loads, wake history and energy transfer."""

import numpy as np
import pytest

from airfoil_panel.unsteady import (
    solve_harmonic,
    solve_time_march,
    strip_loads,
    theodorsen_c,
    theodorsen_loads,
)

PITCH, PLUNGE = np.deg2rad(2.0), 0.03


def test_input_validation():
    with pytest.raises(ValueError):
        solve_harmonic(-0.1, PITCH, 0)
    with pytest.raises(ValueError):
        solve_harmonic(0.5, PITCH, 0, N=1)
    with pytest.raises(ValueError):
        solve_harmonic(0.5, PITCH, 0, M=2.5)
    with pytest.raises(ValueError):
        solve_harmonic(0.5, np.nan, 0)
    with pytest.raises(ValueError):
        solve_time_march(np.zeros(4), np.zeros(3), np.zeros(4), 0.1)
    with pytest.raises(ValueError):
        solve_time_march(np.zeros(4), np.zeros(4), np.zeros(4), -0.1)


def test_steady_limit():
    p = 0.35
    res = solve_harmonic(0, PITCH, 0, p=p, N=32, M=16)
    assert theodorsen_c(0) == 1
    assert res.CL == pytest.approx(2 * np.pi * PITCH, abs=1e-12)
    assert res.Cm == pytest.approx((p - 0.25) * res.CL, abs=1e-12)
    assert res.shed == res.work == 0


def test_added_mass_and_quarter_chord_pitch():
    k = 0.5
    plunge = theodorsen_loads(k, 0, PLUNGE, p=0.5)
    assert plunge["CLnc"] == pytest.approx(-2 * np.pi * k**2 * PLUNGE)
    assert plunge["Cmnc"] == 0
    pitch = theodorsen_loads(k, PITCH, 0, p=0.25)
    assert pitch["Cmc"] == 0
    assert pitch["work"] == pytest.approx(-0.5 * np.pi**2 * k * PITCH**2)


@pytest.mark.parametrize(
    "a,h,lift,moment",
    [
        (PITCH, 0, 0.136139100367 + 0.074233664202j, 0.017383550607 - 0.019992201361j),
        (
            0,
            PLUNGE,
            -0.018715817726 + 0.112708292806j,
            0.009909390678 + 0.011270829281j,
        ),
    ],
)
def test_reference_and_independent_refinements(a, h, lift, moment):
    # Fixed complex targets for exp(+i omega t), p=0.35 and k=0.5.
    target = np.array([lift, moment])
    theory = theodorsen_loads(0.5, a, h)
    np.testing.assert_allclose([theory["CL"], theory["Cm"]], target, atol=1e-12, rtol=0)

    def error(n, m):
        result = solve_harmonic(0.5, a, h, N=n, M=m)
        assert result.work < 0
        return abs(np.array([result.CL, result.Cm]) / target - 1)

    fine = error(256, 512)
    assert np.all(fine < [0.002, 0.004])
    # Resolve the chord and the wake separately, keeping the other grid fixed.
    assert np.all(fine < 0.6 * error(128, 512))
    assert np.all(fine < 0.5 * error(256, 64))


def test_strip_pressure_and_first_moment():
    # A force of 2 at x=0.4, plus a uniform pressure jump of 4 aft of it.
    bins = np.array([0, 0.2, 0.6, 1])
    strips = strip_loads(
        np.array([0.4]), np.array([1.0]), np.array([2.0]), bins=bins, p=0.3
    )
    np.testing.assert_allclose(strips["dCp"], [0, 7, 4])
    np.testing.assert_allclose(strips["dCm"], [0, -0.36, -0.8])


def test_referencing_the_same_motion_to_another_pivot():
    p, shift, h = 0.25, 0.2, 1j * PLUNGE
    first = solve_harmonic(0.2, PITCH, h, p=p, N=48, M=128)
    second = solve_harmonic(0.2, PITCH, h + shift * PITCH, p=p + shift, N=48, M=128)
    np.testing.assert_allclose(first.g, second.g, atol=1e-14)
    assert second.CL == pytest.approx(first.CL, abs=1e-13)
    assert second.Cm == pytest.approx(first.Cm + shift * first.CL, abs=1e-13)
    assert second.work == pytest.approx(first.work, abs=1e-13)


@pytest.mark.parametrize("sign", [-1, 1])
def test_cycle_work_and_strip_totals(sign):
    h = sign * 1j * PLUNGE
    result = solve_harmonic(0.2, PITCH, h, N=64, M=256)
    assert sum(result.strips["dL"]) == pytest.approx(result.CL, abs=1e-13)
    assert sum(result.strips["dCm"]) == pytest.approx(result.Cm, abs=1e-13)
    # Integrate Cm d(alpha) - CL d(h/c) over the prescribed path.
    theta = 2 * np.pi * np.arange(64) / 64
    lift = (result.CL * np.exp(1j * theta)).real
    moment = (result.Cm * np.exp(1j * theta)).real
    integrand = -moment * PITCH * np.sin(theta) + sign * lift * PLUNGE * np.cos(theta)
    assert result.work == pytest.approx(2 * np.pi * integrand.mean(), abs=1e-13)
    assert sign * result.work > 0
    assert result.G + result.shed == pytest.approx(
        result.G * np.exp(-2j * np.pi / result.M), abs=1e-13
    )


def test_causal_wake_boundary_condition_and_kelvin_conservation():
    dt, p = 0.04, 0.27
    t = np.arange(41) * dt
    a, adot, hdot = 0.01 * t**2, 0.02 * t, 0.04 * np.sin(t**2)
    result = solve_time_march(a, adot, hdot, dt, p=p, N=20)
    np.testing.assert_allclose(
        result.g.sum(axis=0), -np.cumsum(result.shed), atol=1e-13, rtol=0
    )
    assert np.max(abs(result.kelvin_residual)) < 1e-13
    # Evaluate each boundary condition directly using only the sheets present
    # at that instant. This catches a time shift even if total circulation closes.
    x = result.x[:, None]
    bound = (1 / (x - result.u)) @ result.g
    edges = 1 + np.arange(len(t) + 1) * dt
    sheets = -np.diff(np.log(edges - x), axis=1) / dt
    for n in range(len(t)):
        wake = sheets[:, : n + 1] @ result.shed[n::-1]
        required = a[n] + hdot[n] + (result.x - p) * adot[n]
        np.testing.assert_allclose(
            (bound[:, n] + wake) / (2 * np.pi), required, atol=1e-12, rtol=0
        )


def test_start_from_rest_recovers_periodic_complex_loads():
    k, n, m = 0.5, 48, 256
    dt = np.pi / (k * m)
    t = np.arange(8 * m + 1) * dt
    phase = np.exp(2j * k * t)
    # Half-cosine ramp over two cycles, including the ramp rate in both velocities.
    arg = np.minimum(k * t / 2, np.pi)
    ramp = (1 - np.cos(arg)) / 2
    derivative = (k / 4 * np.sin(arg) + 2j * k * ramp) * phase
    h = 1j * PLUNGE
    march = solve_time_march(
        PITCH * ramp * phase.real,
        PITCH * derivative.real,
        (h * derivative).real,
        dt,
        N=n,
    )
    periodic = solve_harmonic(k, PITCH, h, N=n, M=m)
    last = slice(-m - 1, -1)  # Only centred time derivatives.
    weights = 2 / m * phase[last].conj()
    # Centred rates have O((2 pi / m)^2) relative error, plus the residual transient.
    assert march.CL[last] @ weights == pytest.approx(periodic.CL, rel=5e-4)
    assert march.Cm[last] @ weights == pytest.approx(periodic.Cm, rel=5e-4)


def test_study_motion_and_energy_tables():
    from examples.unsteady import cycle_rows, phase_rows, ramped_pitch, wake_rows

    k = 0.2
    t = np.array([0.5, 1.2, 1.95, 2.1]) * np.pi / k
    step = 1.0e-5
    numerical = (ramped_pitch(t + step, k)[0] - ramped_pitch(t - step, k)[0]) / (
        2 * step
    )
    np.testing.assert_allclose(ramped_pitch(t, k)[1], numerical, atol=1e-10)
    pitch, plunge, lead = (
        solve_harmonic(k, a, h, N=64, M=128)
        for a, h in ((PITCH, 0), (0, PLUNGE), (PITCH, 1j * PLUNGE))
    )
    phase = next(row for row in phase_rows(k, pitch, plunge) if row["h_lead_deg"] == 90)
    assert phase["work_pitch"] + phase["work_plunge"] == pytest.approx(
        lead.work, abs=1e-13
    )
    power = [r["power"] for r in cycle_rows("comb_h_lead90", lead)]
    assert np.mean(power) * np.pi / k == pytest.approx(lead.work, abs=1e-13)
    wake = list(wake_rows(lead))
    assert wake[-1]["x_right"] == pytest.approx(1 + np.pi / k)
    assert sum(r["strength_re"] for r in wake) * lead.dt == pytest.approx(0, abs=1e-13)
