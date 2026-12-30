"""Coupled pitch and plunge, neutral loads and the first instability."""

import numpy as np
import pytest
from scipy import linalg

from airfoil_panel.flutter import (
    Section,
    aero_matrix,
    continued_pole,
    scan_neutral,
    simulate_wagner,
    solve_neutral_flutter,
    track_modes,
    wagner_flutter,
    wagner_matrix,
)
from airfoil_panel.unsteady import theodorsen_loads


def test_section_validation():
    for bad in (
        {"p": -0.1},
        {"cg": 1.2},
        {"mu": 0},
        {"rg2": -0.1},
        {"sigma": 0},
        {"kt": 0},
        {"zeta": -0.01},
        {"mu": np.nan},
        {"kt": np.inf},
        {"zeta": np.nan},
    ):
        with pytest.raises(ValueError):
            Section(**bad)


def test_dry_modes_and_mass_balance():
    sec = Section()
    omega, modes = sec.dry_modes()
    np.testing.assert_allclose(omega, [0.39843663, 1.02551598], atol=1e-8, rtol=0)
    np.testing.assert_allclose(modes.T @ sec.M @ modes, np.eye(2), atol=1e-12)
    np.testing.assert_allclose(modes.T @ sec.K @ modes, np.diag(omega**2), atol=1e-12)
    # Hold the inertia about the CG and the torsional spring fixed.
    balanced = Section(cg=sec.p)
    assert balanced.M[0, 1] == 0
    assert sec.r2 - balanced.r2 == pytest.approx(0.1**2)
    np.testing.assert_array_equal(sec.K, balanced.K)


def test_zero_speed_keeps_added_mass():
    sec = Section(zeta=0)
    poles = linalg.eigvals(wagner_matrix(sec, 0))
    assert np.count_nonzero(abs(poles) < 1e-12) == 2
    added = np.array([[1, 0.3], [0.3, 0.125 + 0.3**2]]) / sec.mu
    expected = np.sqrt(linalg.eigvalsh(sec.K, sec.M + added))
    np.testing.assert_allclose(
        np.sort(poles[poles.imag > 0].imag), expected, rtol=1e-10
    )


def test_divergence_is_a_zero_frequency_instability():
    assert np.isinf(Section(p=0.25).v_divergence)
    assert np.isinf(Section(p=0.2).v_divergence)
    sec = Section()
    assert sec.v_divergence == pytest.approx(np.sqrt(12))
    vd = sec.v_divergence
    assert min(abs(linalg.eigvals(wagner_matrix(sec, vd)))) < 1e-10
    static = sec.K - vd**2 * aero_matrix(0, sec.p) / (np.pi * sec.mu)
    assert abs(np.linalg.det(static)) < 1e-12


def test_semichord_coordinates_and_force_signs():
    k, p = 0.37, 0.42
    y, alpha = 0.022 - 0.035j, -0.01 + 0.014j
    # The aerodynamic solver takes h/c, while the structural model uses h/b.
    direct = theodorsen_loads(k, alpha, y / 2, p)
    np.testing.assert_allclose(
        aero_matrix(k, p) @ [y, alpha],
        [-direct["CL"], 2 * direct["Cm"]],
        rtol=1e-12,
    )


def test_undamped_hodges_pierce_section():
    hp = Section(p=0.4, cg=0.45, zeta=0)
    assert hp.r2 == pytest.approx(0.24)
    wag = wagner_flutter(hp)
    theo = scan_neutral(hp)
    # Matching-model targets from independent harmonic determinants.
    assert wag.V == pytest.approx(2.170361892762, abs=1e-8)
    assert theo.V == pytest.approx(2.183914959274, abs=1e-8)
    assert theo.omega == pytest.approx(0.648983536806, abs=1e-8)
    assert abs(theo.w_aero) < 1e-10
    assert theo.w_damp == 0
    # The published six-state Peters model has a different wake approximation.
    assert theo.V == pytest.approx(2.165, rel=0.01)
    assert theo.omega == pytest.approx(0.6545, rel=0.01)


def test_neutral_mode_and_energy_balance():
    sec = Section()
    result = scan_neutral(sec)
    assert result.V == pytest.approx(2.462586119845, abs=1e-8)
    assert result.omega == pytest.approx(0.640215216265, abs=1e-8)
    assert result.k == pytest.approx(result.omega / result.V)
    np.testing.assert_allclose(
        result.q, [1.25864236721 + 0.80042266136j, 1], atol=1e-8, rtol=0
    )
    assert result.residual < 1e-10
    # Integrate the aerodynamic power over a cycle using Phase 6 loads.
    y, alpha = result.q
    loads = theodorsen_loads(result.k, alpha, y / 2, sec.p)
    phase = np.exp(2j * np.pi * np.arange(64) / 64)
    power = -(loads["CL"] * phase).real * (1j * y * phase).real
    power += 2 * (loads["Cm"] * phase).real * (1j * alpha * phase).real
    work = 2 * result.V**2 / sec.mu * power.mean()
    assert work == pytest.approx(0.0227264881514, abs=1e-9)
    assert result.w_aero == pytest.approx(work, abs=1e-10)
    assert result.w_damp == pytest.approx(work, abs=1e-10)


def test_continued_theodorsen_pole_crosses_into_growth():
    sec = Section()
    neutral = scan_neutral(sec, n=481)
    pole = continued_pole(sec, neutral.V, 1j * neutral.omega)
    assert pole == pytest.approx(1j * neutral.omega, abs=1e-10)
    below = continued_pole(sec, 0.95 * neutral.V, pole)
    above = continued_pole(sec, 1.05 * neutral.V, pole)
    assert below.real < 0 < above.real
    assert below.imag > pole.imag > above.imag > 0


def test_mass_balance_and_spring_trends_at_fixed_reference_frequency():
    base = scan_neutral(Section())
    balanced = scan_neutral(Section(cg=0.35))
    stiff = scan_neutral(Section(kt=1.25))
    assert base.V < stiff.V < balanced.V < Section().v_divergence
    assert Section(kt=1.25).v_divergence == pytest.approx(
        np.sqrt(1.25) * Section().v_divergence
    )


def test_flutter_crossing_and_real_pole_are_distinct():
    sec = Section()
    wag = wagner_flutter(sec)
    assert wag.V == pytest.approx(2.43992892556, abs=1e-8)
    speeds = np.linspace(0, 1.02 * wag.V, 103)
    modes = track_modes(sec, speeds)
    branch = np.argmax(modes.growth[100])
    assert modes.max_real_root[100] < 0
    assert modes.freq[100, branch] == pytest.approx(wag.omega, abs=1e-9)
    assert abs(modes.growth[100, branch]) < 1e-9
    assert modes.growth[99, branch] < 0 < modes.growth[101, branch]
    assert modes.damping[99, branch] > 0 > modes.damping[101, branch]


def test_aft_axis_diverges_before_flutter():
    sec = Section(p=0.42)
    assert scan_neutral(sec).V > sec.v_divergence
    assert wagner_flutter(sec) is None
    for scale, sign in [(0.99, -1), (1.01, 1)]:
        poles = linalg.eigvals(wagner_matrix(sec, scale * sec.v_divergence))
        assert max(poles[poles.imag > 0].real) < 0
        assert np.sign(max(poles[abs(poles.imag) < 1e-9].real)) == sign


def test_release_below_and_above_flutter():
    sec = Section()
    vf = wagner_flutter(sec).V
    tau = np.linspace(0, 80, 801)
    x0 = np.array([0, np.deg2rad(0.5), 0, 0, 0, 0])
    ratios = []
    for scale in (0.95, 1.05):
        trace = simulate_wagner(sec, scale * vf, x0, tau)
        np.testing.assert_array_equal(trace[0], x0)
        ratios.append(max(abs(trace[-200:, 1])) / max(abs(trace[:200, 1])))
    assert ratios[0] < 0.5 and ratios[1] > 1.5


def test_solver_input_guards():
    sec = Section()
    with pytest.raises(ValueError):
        simulate_wagner(sec, 1, np.zeros(6), [0, 0.2, 0.1])
    with pytest.raises(ValueError):
        wagner_matrix(sec, np.inf)
    with pytest.raises(ValueError):
        solve_neutral_flutter(sec, (2, np.nan))
    with pytest.raises(ValueError):
        continued_pole(sec, 1, 0j)
    with pytest.raises(ValueError):
        scan_neutral(sec, n=1)


def test_discrete_wake_converges_towards_theodorsen():
    sec = Section()
    ref = scan_neutral(sec)
    seed = (ref.V, ref.omega)
    errors = []
    for n in (64, 128):
        res = solve_neutral_flutter(sec, seed, "discrete", N=n, M=512)
        assert res.residual < 1e-10
        assert res.w_damp == pytest.approx(res.w_aero, abs=1e-10)
        errors.append(np.abs(np.array([res.V, res.omega]) - seed))
    assert np.all(errors[1] < 0.6 * errors[0])
    assert np.all(errors[1] < [0.0015, 0.0007])


def test_study_damping_and_neutral_cycle():
    from examples.flutter import OMEGA0, RHO, B
    from examples.flutter_motion import cycle_rows, mode_rows

    sec = Section()
    wag = wagner_flutter(sec)
    rows = mode_rows(sec, wag, B, OMEGA0)
    neutral = next(r for r in rows if r["branch"] == "high" and r["V"] == wag.V)
    assert neutral["aero_damping_pct"] < 0 < neutral["structural_damping_pct"]
    assert neutral["damping_pct"] == pytest.approx(0, abs=1e-9)
    theo = scan_neutral(sec)
    cycle = cycle_rows(sec, theo, B, OMEGA0, RHO)
    assert cycle[-1]["work_aero_Jm"] == pytest.approx(0.2697541031, abs=1e-8)
    assert cycle[-1]["work_loss_Jm"] == pytest.approx(
        cycle[-1]["work_aero_Jm"], abs=1e-10
    )
    for row in cycle:
        pivot = (1 - sec.p) * row["LE_mm"] + sec.p * row["TE_mm"]
        assert pivot == pytest.approx(-row["h_mm"], abs=1e-10)


def test_axis_switch_preserves_dimensional_reference():
    from examples.flutter import SPEED, transitions

    sec = Section()
    switch = transitions(sec, wagner_flutter(sec), scan_neutral(sec))
    for name in ("p", "cg"):
        crossed = Section(**{name: switch[name + "_switch"]})
        assert scan_neutral(crossed).V == pytest.approx(crossed.v_divergence, abs=1e-8)
    assert switch["U_switch"] == pytest.approx(82.44618, abs=1e-4)
    assert switch["U_divergence"] == pytest.approx(SPEED * sec.v_divergence)
