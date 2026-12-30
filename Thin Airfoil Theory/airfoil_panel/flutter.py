"""Linear pitch and plunge of a typical section in incompressible flow.

Time is omega0*t, V = U/(b*omega0) and b is semichord. The coordinates
are downward h/b and nose-up alpha, in radians. The same reference
frequency omega0 is retained when the springs or inertia change.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from scipy import linalg, optimize
from scipy.special import kve

from airfoil_panel.unsteady import solve_harmonic, theodorsen_c, theodorsen_loads

EPS = np.array([0.0455, 0.3], dtype=float)
COEF = np.array([0.165, 0.335], dtype=float)


@dataclass(frozen=True)
class Section:
    """p and cg are chord fractions. rg2 is I_cg/(m b²), mu is m/(pi rho b²).

    sigma = sqrt(K_h/m)/omega0. kt scales the reference pitch spring
    0.24 m b² omega0². zeta is the damping ratio for each uncoupled DOF.
    """

    p: float = 0.35
    cg: float = 0.40
    mu: float = 20.0
    rg2: float = 0.23
    sigma: float = 0.4
    kt: float = 1.0
    zeta: float = 0.005

    def __post_init__(self) -> None:
        if not all(math.isfinite(v) for v in vars(self).values()):
            raise ValueError("section parameters must be finite")
        if not (0.0 <= self.p <= 1.0 and 0.0 <= self.cg <= 1.0):
            raise ValueError("p and cg must lie in [0, 1]")
        if min(self.mu, self.rg2, self.sigma, self.kt) <= 0.0 or self.zeta < 0.0:
            raise ValueError("mu, rg2, sigma, kt must be > 0 and zeta >= 0")

    @property
    def a(self) -> float:
        return 2.0 * self.p - 1.0

    @property
    def x(self) -> float:
        return 2.0 * (self.cg - self.p)

    @property
    def r2(self) -> float:
        return self.rg2 + self.x * self.x

    @property
    def M(self) -> np.ndarray:
        return np.array([[1.0, self.x], [self.x, self.r2]], dtype=float)

    @property
    def K(self) -> np.ndarray:
        return np.diag([self.sigma * self.sigma, 0.24 * self.kt])

    @property
    def D(self) -> np.ndarray:
        return np.diag(2.0 * self.zeta * np.sqrt(np.diag(self.M) * np.diag(self.K)))

    @property
    def v_divergence(self) -> float:
        return (
            math.inf
            if self.p <= 0.25
            else math.sqrt(self.mu * self.K[1, 1] / (2.0 * (self.a + 0.5)))
        )

    def dry_modes(self) -> tuple[np.ndarray, np.ndarray]:
        w2, vecs = linalg.eigh(self.K, self.M)
        return np.sqrt(w2), vecs


@dataclass(frozen=True)
class ModeTrack:
    V: np.ndarray
    eigvals: np.ndarray
    growth: np.ndarray
    freq: np.ndarray
    damping: np.ndarray
    max_real_root: np.ndarray
    vectors: np.ndarray


@dataclass(frozen=True)
class WagnerResult:
    V: float
    omega: float
    k: float
    eigval: complex
    q: np.ndarray
    max_real_root: float


@dataclass(frozen=True)
class NeutralResult:
    method: str
    V: float
    omega: float
    k: float
    q: np.ndarray
    Q: np.ndarray
    w_aero: float
    w_damp: float
    residual: float
    sv_ratio: float


def _norm_mode(q: np.ndarray) -> np.ndarray:
    """Unit pitch with a real phase origin, retaining the plunge phase."""
    if abs(q[1]) < 1e-12 * np.linalg.norm(q):
        raise ArithmeticError("mode has no resolvable pitch")
    return q / q[1]


def wagner_matrix(sec: Section, V: float) -> np.ndarray:
    """Jones two-lag state matrix in [h/b, alpha, (h/b)′, alpha′, z1, z2].

    Both lag states follow w = V alpha + (h/b)′ + (1/2-a) alpha′.
    Added mass is moved to the left before solving for accelerations.
    """
    if not np.isfinite(V) or V < 0:
        raise ValueError("V must be nonnegative and finite")
    a = sec.a
    m_eff = sec.M + np.array([[1.0, -a], [-a, 0.125 + a * a]]) / sec.mu
    b_c = (2.0 * V / sec.mu) * np.array([-1.0, a + 0.5])
    b_nc = (V / sec.mu) * np.array([[0.0, -1.0], [0.0, -(0.5 - a)]])
    rhs_q = -sec.K + np.outer(b_c, [0.0, 0.5 * V])
    rhs_dq = -sec.D + b_nc + np.outer(b_c, [0.5, 0.5 * (0.5 - a)])
    A = np.zeros((6, 6), dtype=float)
    A[:2, 2:4] = np.eye(2)
    A[2:4, :] = linalg.solve(m_eff, np.hstack([rhs_q, rhs_dq, np.outer(b_c, COEF)]))
    ev = EPS * V
    A[4:, :2] = np.outer(ev, [0.0, V])
    A[4:, 2:4] = np.outer(ev, [1.0, 0.5 - a])
    A[4:, 4:] = -np.diag(ev)
    return A


def simulate_wagner(
    sec: Section, V: float, x0: np.ndarray, tau: np.ndarray
) -> np.ndarray:
    """Propagate a six-component perturbation specified at tau[0]."""
    A, tau = wagner_matrix(sec, V), np.asarray(tau, dtype=float)
    if (
        tau.ndim != 1
        or not tau.size
        or not np.all(np.isfinite(tau))
        or np.any(np.diff(tau) <= 0)
    ):
        raise ValueError("time samples must be finite and strictly increasing")
    if np.shape(x0) != (6,) or np.iscomplexobj(x0) or not np.all(np.isfinite(x0)):
        raise ValueError("expected six real, finite initial states")
    out = np.empty((len(tau), 6), dtype=float)
    out[0] = np.asarray(x0, dtype=float)
    dt = np.diff(tau)
    step = (
        linalg.expm(A * dt[0])
        if dt.size and np.allclose(dt, dt[0], atol=0, rtol=1e-11)
        else None
    )
    for i, h in enumerate(dt):
        out[i + 1] = (step if step is not None else linalg.expm(A * h)) @ out[i]
    return out


def track_modes(sec: Section, v_grid: np.ndarray, imag_tol: float = 1e-7) -> ModeTrack:
    """Follow two oscillatory pairs by pole proximity and shape correlation.

    vectors[i, :, j] holds the displacement components of branch j at speed i.
    Fail explicitly if the two-mode interpretation breaks down.
    """
    grid = np.asarray(v_grid, dtype=float)
    if grid.ndim != 1 or not grid.size or np.any(np.diff(grid) <= 0):
        raise ValueError("use an increasing speed grid")
    tracked = np.empty((len(grid), 2), complex)
    shapes = np.empty((len(grid), 2, 2), complex)
    real = np.empty(len(grid))
    for i, V in enumerate(grid):
        vals, vecs = linalg.eig(wagner_matrix(sec, V))
        osc = np.flatnonzero(vals.imag > imag_tol)
        if len(osc) != 2:
            raise ValueError(f"expected two oscillatory pairs at V={V}")
        real[i] = vals.real[abs(vals.imag) <= imag_tol].max()
        modes = vecs[:2, osc]
        modes /= np.linalg.norm(modes, axis=0)
        if i == 0:
            order = vals[osc].imag.argsort()
        else:
            mac = abs(shapes[i - 1].conj().T @ modes) ** 2
            cost = abs(tracked[i - 1, :, None] - vals[osc]) + 0.5 * (1 - mac)
            order = optimize.linear_sum_assignment(cost)[1]
        tracked[i] = vals[osc[order]]
        shapes[i] = modes[:, order]
    return ModeTrack(
        grid,
        tracked,
        tracked.real,
        tracked.imag,
        -tracked.real / abs(tracked),
        real,
        shapes,
    )


def wagner_flutter(
    sec: Section, v_max: float | None = None, n_scan: int = 160, imag_tol: float = 1e-6
) -> WagnerResult | None:
    """First bracketed, oscillatory loss of stability before static divergence.

    None means no crossing detected in this finite scan. An upper bound of
    8 is used when neither a user limit nor a finite divergence speed exists.
    """
    limit = sec.v_divergence
    if v_max is not None:
        if not np.isfinite(v_max) or v_max <= 0:
            raise ValueError("v_max must be finite and positive")
        limit = min(limit, v_max)
    if not math.isfinite(limit):
        limit = 8.0
    if not isinstance(n_scan, (int, np.integer)) or n_scan < 2:
        raise ValueError("n_scan must be an integer >= 2")

    def growth(v):
        poles = linalg.eigvals(wagner_matrix(sec, v))
        osc = poles[poles.imag > imag_tol]
        return float(osc.real.max()) if osc.size else np.nan

    grid = np.linspace(1e-5 * limit, limit, n_scan)
    last = growth(grid[0])
    for lo, hi in pairwise(grid):
        current = growth(hi)
        if last < 0 <= current:
            vf = optimize.brentq(growth, lo, hi, xtol=1e-11)
            vals, vecs = linalg.eig(wagner_matrix(sec, vf))
            osc = np.flatnonzero(vals.imag > imag_tol)
            best = osc[np.argmax(vals.real[osc])]
            lam = complex(vals[best])
            if abs(lam.real) > 1e-8 or vf >= sec.v_divergence:
                raise ArithmeticError("not an isolated oscillatory crossing")
            real = vals.real[abs(vals.imag) <= imag_tol]
            return WagnerResult(
                vf,
                lam.imag,
                lam.imag / vf,
                lam,
                _norm_mode(vecs[:2, best]),
                float(real.max()) if real.size else -math.inf,
            )
        last = current
    return None


def aero_matrix(
    k: float, p: float, method: str = "theodorsen", N: int = 256, M: int = 1024
) -> np.ndarray:
    """Map [h/b, alpha] to [-CL, 2 Cm] with Phase 6 chord units."""
    if not np.isfinite([k, p]).all() or k < 0 or not 0 <= p <= 1:
        raise ValueError("expected k >= 0 and p in [0, 1]")
    if method == "wagner":
        # Eliminate the lag states at s = i omega.
        C = 0.5 + COEF @ (EPS / (EPS + 1j * k))
        return np.pi * _load_kernel(2 * p - 1, 1j * k, C)
    if method == "theodorsen":
        rh, ra = theodorsen_loads(k, 0.0, 0.5, p), theodorsen_loads(k, 1.0, 0.0, p)
        return np.array(
            [[-rh["CL"], -ra["CL"]], [2.0 * rh["Cm"], 2.0 * ra["Cm"]]],
            dtype=np.complex128,
        )
    if method == "discrete":
        rh, ra = (
            solve_harmonic(k, 0.0, 0.5, p, N, M),
            solve_harmonic(k, 1.0, 0.0, p, N, M),
        )
        return np.array(
            [[-rh.CL, -ra.CL], [2.0 * rh.Cm, 2.0 * ra.Cm]], dtype=np.complex128
        )
    raise ValueError(f"Unknown aero method: {method}")


def flutter_matrix(
    sec: Section,
    V: float,
    omega: float,
    method: str = "theodorsen",
    N: int = 256,
    M: int = 1024,
) -> tuple[np.ndarray, np.ndarray]:
    """Return dynamic stiffness and the unscaled aerodynamic matrix."""
    if V <= 0 or omega < 0 or not np.isfinite([V, omega]).all():
        raise ValueError("expected finite positive speed and nonnegative frequency")
    Q = aero_matrix(omega / V, sec.p, method=method, N=N, M=M)
    structure = sec.K - omega**2 * sec.M + 1j * omega * sec.D
    return structure - V**2 / (np.pi * sec.mu) * Q, Q


def solve_neutral_flutter(
    sec: Section,
    seed: tuple[float, float] | None = None,
    method: str = "theodorsen",
    N: int = 256,
    M: int = 1024,
) -> NeutralResult:
    """Refine a positive harmonic neutral point, with no imposed phase.

    The oscillatory boundary can lie beyond static divergence. Compare it
    with sec.v_divergence before interpreting it as the first instability.
    """
    if seed is None:
        initial = scan_neutral(sec)
        if method == "theodorsen":
            return initial
        seed = (initial.V, initial.omega)
    if np.shape(seed) != (2,) or not np.all(np.isfinite(seed)) or min(seed) <= 0:
        raise ValueError("seed needs positive finite V, omega")

    def res(log_x):
        v, om = np.exp(log_x)
        d = np.linalg.det(flutter_matrix(sec, v, om, method, N, M)[0])
        return np.array([d.real, d.imag])

    sol = optimize.root(res, np.log(seed), tol=1e-10)
    vf, om = np.exp(sol.x)
    F, Q = flutter_matrix(sec, vf, om, method, N, M)
    _, s, vh = np.linalg.svd(F)
    q = _norm_mode(vh[-1].conj())
    qa = np.vdot(q, (vf**2 / (np.pi * sec.mu)) * (Q @ q))
    wa = float(np.pi * qa.imag)
    wd = float(np.pi * om * np.vdot(q, sec.D @ q).real)
    rn = float(np.linalg.norm(F @ q))
    if (
        not sol.success
        or not np.isfinite([vf, om, rn]).all()
        or rn > 1e-8
        or s[-1] / s[0] > 1e-8
    ):
        raise ArithmeticError(f"unresolved {method} neutral point, residual {rn:.3g}")
    return NeutralResult(
        method,
        float(vf),
        float(om),
        float(om / vf),
        q,
        Q,
        wa,
        wd,
        rn,
        float(s[-1] / s[0]),
    )


def _load_kernel(a, z, C):
    """Generalised aerodynamic matrix divided by pi, z = s/V.

    Semichord form for the independent frequency scan and complex poles.
    """
    Q = np.empty(np.shape(z) + (2, 2), complex)
    Q[..., 0, 0] = -2 * z * C - z * z
    Q[..., 0, 1] = -2 * (1 + (0.5 - a) * z) * C + a * z * z - z
    Q[..., 1, 0] = 2 * (a + 0.5) * z * C + a * z * z
    Q[..., 1, 1] = (
        2 * (a + 0.5) * (1 + (0.5 - a) * z) * C
        - (0.5 - a) * z
        - (0.125 + a * a) * z * z
    )
    return Q


def scan_neutral(sec: Section, n: int = 241) -> NeutralResult:
    """Find low-speed neutral candidates over k=0.01..10 and 0<V<=6.

    At each k, inverse speed d satisfies the quadratic eigenproblem
    [d² K + i k d D - (k² M + Q/(pi mu))]q = 0. Follow neighbours
    through the real axis, then refine using the Phase 6 unit loads.
    A finite scan can miss tangencies or very narrow unstable regions.
    """
    if not isinstance(n, (int, np.integer)) or n < 3:
        raise ValueError("n must be an integer >= 3")
    k = np.geomspace(0.01, 10.0, n)
    B = (
        k[:, None, None] ** 2 * sec.M
        + _load_kernel(sec.a, 1j * k, theodorsen_c(k)) / sec.mu
    )
    companion = np.zeros((n, 4, 4), complex)
    companion[:, :2, 2:] = np.eye(2)
    companion[:, 2:, :2] = B / np.diag(sec.K)[None, :, None]
    companion[:, 2:, 2:] = -1j * k[:, None, None] * np.linalg.solve(sec.K, sec.D)
    roots = np.linalg.eigvals(companion)
    start = roots[:-1]
    nearest = abs(start[:, :, None] - roots[1:, None, :]).argmin(axis=2)
    end = np.take_along_axis(roots[1:], nearest, axis=1)
    crossings = np.argwhere(
        (start.imag * end.imag <= 0) & (start.real > 0) & (end.real > 0)
    )
    candidates = []
    for i, j in crossings:
        v = 2 / (start[i, j] + end[i, j]).real
        if v > 6.5:
            continue
        result = solve_neutral_flutter(sec, (v, v * np.sqrt(k[i] * k[i + 1])))
        if result.V <= 6 and k[i] * (1 - 1e-8) <= result.k <= k[i + 1] * (1 + 1e-8):
            candidates.append(result)
    if not candidates:
        raise ValueError("no resolved harmonic crossing in the scan window")
    return min(candidates, key=lambda r: r.V)


def continued_pole(sec: Section, V: float, seed: complex) -> complex:
    """Follow an upper-half-plane pole near flutter using complex frequency.

    K1(z)/(K0(z)+K1(z)) continues Theodorsen's function from z = i k.
    Scaled Bessel functions cancel the common exponential factor.
    """
    if V <= 0 or not np.isfinite(V) or not np.isfinite(seed) or seed.imag <= 0:
        raise ValueError("expected positive speed and an oscillatory pole seed")

    def residual(pair):
        s = complex(*pair)
        z = s / V
        c1 = kve(1, z)
        C = c1 / (c1 + kve(0, z))
        F = (
            sec.K
            + s * sec.D
            + s * s * sec.M
            - V**2 * _load_kernel(sec.a, z, C) / sec.mu
        )
        d = np.linalg.det(F)
        return [d.real, d.imag]

    sol = optimize.root(residual, [seed.real, seed.imag], tol=1e-10)
    if not sol.success or sol.x[1] <= 0 or np.linalg.norm(sol.fun) > 1e-9:
        raise ArithmeticError("could not resolve oscillatory pole")
    return complex(*sol.x)
