"""Linear unsteady thin-airfoil loads from a convected vortex sheet.

Chord and freestream speed are unity. Time is Ut/c, h is downward plunge
divided by chord, alpha is nose-up in radians, and p is the pivot x/c.
Lift is positive up, moment positive nose-up, circulation positive clockwise.
Complex amplitudes multiply exp(2ik Ut/c). Theodorsen is a separate reference.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.signal import fftconvolve
from scipy.special import gammaln, hankel2


@dataclass(frozen=True)
class HarmonicResult:
    """Periodic solution, including bound and newly released circulations G and shed."""

    k: float
    A: complex
    H: complex
    p: float
    N: int
    M: int
    dt: float
    u: np.ndarray
    x: np.ndarray
    g: np.ndarray
    gdot: np.ndarray
    G: complex
    shed: complex
    CL: complex
    Cm: complex
    work: float
    strips: dict[str, np.ndarray]


@dataclass(frozen=True)
class TimeMarchResult:
    """Start-up solution with arrays indexed by time along the last axis."""

    tau: np.ndarray
    dt: float
    p: float
    u: np.ndarray
    x: np.ndarray
    g: np.ndarray
    gdot: np.ndarray
    G: np.ndarray
    shed: np.ndarray
    kelvin_residual: np.ndarray
    CL: np.ndarray
    Cm: np.ndarray


def _check_int(val: int, name: str, lo: int = 1) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)) or int(val) < lo:
        raise ValueError(f"{name} must be an integer >= {lo}")
    return int(val)


def _check_real(
    val: float, name: str, positive: bool = False, nonneg: bool = False
) -> float:
    x = float(val)
    if not np.isfinite(x) or (positive and x <= 0.0) or (nonneg and x < 0.0):
        raise ValueError(f"invalid {name}: {val}")
    return x


def _check_complex(val: complex, name: str) -> complex:
    z = complex(val)
    if not (np.isfinite(z.real) and np.isfinite(z.imag)):
        raise ValueError(f"{name} must be finite")
    return z


def cycle_work(CL: complex, Cm: complex, A: complex, H: complex) -> float:
    """Fluid work over a cycle per unit span, divided by q c²."""
    return float(np.pi * np.imag(Cm * np.conj(A) - CL * np.conj(H)))


def theodorsen_c(k: float | np.ndarray) -> complex | np.ndarray:
    """Theodorsen function for non-negative reduced frequency k = omega c/(2U)."""
    if np.iscomplexobj(k):
        raise ValueError("k must be real")
    k_arr = np.asarray(k, dtype=float)
    if np.any(~np.isfinite(k_arr)) or np.any(k_arr < 0.0):
        raise ValueError("k must be finite and >= 0")
    out = np.ones(k_arr.shape, dtype=complex)
    mask = k_arr > 0.0
    if np.any(mask):
        km = k_arr[mask]
        h1, h0 = hankel2(1, km), hankel2(0, km)
        out[mask] = h1 / (h1 + 1j * h0)
    return out.item() if k_arr.ndim == 0 else out


def theodorsen_loads(
    k: float, A: complex, H: complex, p: float = 0.35
) -> dict[str, complex | float]:
    """Reference phasors with circulatory (c) and non-circulatory (nc) parts.

    Work at k=0 denotes the k -> 0+ path integral, as in solve_harmonic.
    """
    k = _check_real(k, "k", nonneg=True)
    p = _check_real(p, "p")
    A, H = _check_complex(A, "A"), _check_complex(H, "H")
    C, s, r = complex(theodorsen_c(k)), 2j * k, p - 0.5
    CLc = 2.0 * np.pi * C * (A + s * H + (0.75 - p) * s * A)
    CLnc = 0.5 * np.pi * (s * s * H + s * A - r * s * s * A)
    Cmc = (p - 0.25) * CLc
    Cmnc = (
        0.5
        * np.pi
        * (r * s * s * H - (0.75 - p) * s * A - (1.0 / 32.0 + r * r) * s * s * A)
    )
    CL, Cm = CLc + CLnc, Cmc + Cmnc
    return {
        "C": C,
        "CLc": CLc,
        "CLnc": CLnc,
        "CL": CL,
        "Cmc": Cmc,
        "Cmnc": Cmnc,
        "Cm": Cm,
        "work": cycle_work(CL, Cm, A, H),
    }


def discretize(N: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Interlaced cosine-spaced vortices, controls and downwash influence matrix."""
    N = _check_int(N, "N", lo=2)
    j = np.arange(N, dtype=float)
    denom = N + 0.5
    u = 0.5 * (1.0 - np.cos((j + 0.5) * np.pi / denom))
    x = 0.5 * (1.0 - np.cos((j + 1.0) * np.pi / denom))
    D = 1.0 / (2.0 * np.pi * (x[:, None] - u[None, :]))
    return u, x, D


def forces_from_vortices(
    u: np.ndarray, g: np.ndarray, gdot: np.ndarray, p: float = 0.35
) -> tuple[np.ndarray, np.ndarray]:
    """Integrate the sheet and its cumulative time derivative over the chord."""
    u_col = u[:, None] if g.ndim == 2 else u
    CL = 2.0 * np.sum(g + (1.0 - u_col) * gdot, axis=0)
    Cm = 2.0 * np.sum((p - u_col) * g, axis=0) - np.sum(
        ((1.0 - p) ** 2 - (u_col - p) ** 2) * gdot, axis=0
    )
    return CL, Cm


def strip_loads(
    u: np.ndarray,
    g: np.ndarray,
    gdot: np.ndarray,
    bins: int | np.ndarray = 32,
    p: float = 0.35,
) -> dict[str, np.ndarray]:
    """Bin the pressure jump (lower minus upper), retaining exact first moments.

    Each vortex contributes a point force and a pressure step extending from
    u to the trailing edge. Clip that step to the strip before integrating.
    """
    edges = (
        np.linspace(0.0, 1.0, _check_int(bins, "bins", lo=1) + 1)
        if isinstance(bins, (int, np.integer))
        else np.asarray(bins, dtype=float)
    )
    if (
        edges.ndim != 1
        or edges.size < 2
        or not np.all(np.diff(edges) > 0.0)
        or not (edges[0] == 0.0 and edges[-1] == 1.0)
    ):
        raise ValueError("bins must be strictly increasing from 0 to 1")
    a, b = edges[:-1, None], edges[1:, None]
    clipped = np.clip(u[None, :], a, b)
    idx = np.clip(np.searchsorted(edges, u, side="right") - 1, 0, edges.size - 2)
    dtype = np.result_type(g, gdot, float)
    g_bin, gm_bin = (
        np.zeros(edges.size - 1, dtype=dtype),
        np.zeros(edges.size - 1, dtype=dtype),
    )
    np.add.at(g_bin, idx, g)
    np.add.at(gm_bin, idx, (p - u) * g)
    dL = 2.0 * g_bin + 2.0 * ((b - clipped) @ gdot)
    dCm = 2.0 * gm_bin - (((b - p) ** 2 - (clipped - p) ** 2) @ gdot)
    width = edges[1:] - edges[:-1]
    return {
        "edges": edges,
        "centers": 0.5 * (edges[:-1] + edges[1:]),
        "dL": dL,
        "dCp": dL / width,
        "dCm": dCm,
    }


def solve_harmonic(
    k: float,
    A: complex,
    H: complex,
    p: float = 0.35,
    N: int = 256,
    M: int = 1024,
    n_bins: int = 32,
) -> HarmonicResult:
    """Solve for bound strengths with an infinite periodic wake.

    N is the vortex count, M the number of uniform sheets shed per period.
    At k=0 there is no wake or finite period. Work is the quasi-static
    path integral (k -> 0+), which can be nonzero for combined motion.
    """
    k, p = _check_real(k, "k", nonneg=True), _check_real(p, "p")
    A, H = _check_complex(A, "A"), _check_complex(H, "H")
    N, M = _check_int(N, "N", lo=2), _check_int(M, "M", lo=4)
    u, x, D = discretize(N)
    s = 2j * k
    rhs = np.asarray(A + s * H + (x - p) * s * A, dtype=complex)
    if k == 0.0:
        dt, factor, g = np.inf, 0.0j, np.linalg.solve(D, rhs)
    else:
        dt = np.pi / (k * M)
        m = np.arange(M, dtype=float)
        # Group wake ages m + l*M by their identical phase factors. The sum
        # of log influences over l is a log-gamma difference plus a common
        # divergent constant, which cancels over the M roots of unity.
        d = ((1.0 - x[:, None]) / dt + m[None, :]) / M
        factor = np.expm1(-2j * np.pi / M)
        K = (
            factor
            / (2.0 * np.pi * dt)
            * ((gammaln(d + 1.0 / M) - gammaln(d)) @ np.exp(-2j * np.pi * m / M))
        )
        # Kelvin shedding is proportional to the sum of all bound strengths.
        g = np.linalg.solve(D + K[:, None], rhs)
    gdot = s * g
    CL, Cm = forces_from_vortices(u, g, gdot, p)
    G = complex(np.sum(g))
    strips = strip_loads(u, g, gdot, bins=n_bins, p=p)
    return HarmonicResult(
        k,
        A,
        H,
        p,
        N,
        M,
        dt,
        u,
        x,
        g,
        gdot,
        G,
        complex(factor * G),
        complex(CL),
        complex(Cm),
        cycle_work(CL, Cm, A, H),
        strips,
    )


def solve_time_march(
    alpha: np.ndarray,
    alpha_dot: np.ndarray,
    h_dot: np.ndarray,
    dt: float,
    p: float = 0.35,
    N: int = 128,
) -> TimeMarchResult:
    """March from zero circulation with all previously shed sheets retained.

    Supply real alpha, d(alpha)/d(tau) and d(h)/d(tau) at equal steps dt.
    The circulation solve is causal. Loads are postprocessed with centred
    differences in the interior and second-order one-sided endpoints.
    """
    dt, p, N = (
        _check_real(dt, "dt", positive=True),
        _check_real(p, "p"),
        _check_int(N, "N", lo=2),
    )
    if any(np.iscomplexobj(v) for v in (alpha, alpha_dot, h_dot)):
        raise ValueError("time series inputs must be real")
    a_arr, ad_arr, hd_arr = (
        np.asarray(v, dtype=float) for v in (alpha, alpha_dot, h_dot)
    )
    if not (
        a_arr.ndim == ad_arr.ndim == hd_arr.ndim == 1
        and a_arr.size == ad_arr.size == hd_arr.size
        and a_arr.size >= 3
    ):
        raise ValueError(
            "alpha, alpha_dot, h_dot must be 1D arrays of equal length >= 3"
        )
    if not (
        np.all(np.isfinite(a_arr))
        and np.all(np.isfinite(ad_arr))
        and np.all(np.isfinite(hd_arr))
    ):
        raise ValueError("time series inputs must be finite")
    T = a_arr.size
    u, x, D = discretize(N)
    ages = np.arange(T, dtype=float)
    W = -np.log1p(dt / (1.0 - x[:, None] + ages[None, :] * dt)) / (2.0 * np.pi * dt)
    # Eliminate the bound system once. b maps each unit of shed
    # circulation to the corresponding change in total downwash response.
    V = np.linalg.solve(D, W)
    b = V.sum(axis=0)
    d1, d2 = np.linalg.solve(D, np.column_stack((np.ones(N), x - p))).T
    R = d1[:, None] * (a_arr + hd_arr)[None, :] + d2[:, None] * ad_arr[None, :]
    r_sum = R.sum(axis=0)
    shed = np.empty(T, dtype=float)
    g_prev, denom = 0.0, 1.0 - b[0]
    # The new strip has strength G_prev - G_n. Solve its feedback
    # simultaneously with G_n, using only the older wake for hist.
    for n in range(T):
        hist = float(np.dot(b[1 : n + 1], shed[:n][::-1])) if n else 0.0
        gn = (r_sum[n] - b[0] * g_prev - hist) / denom
        shed[n] = g_prev - gn
        g_prev = gn
    # Recover the individual strengths from the solved shedding history.
    g = R - fftconvolve(V, shed[None, :], mode="full", axes=1)[:, :T]
    gdot = np.gradient(g, dt, axis=1, edge_order=2)
    G = g.sum(axis=0)
    CL, Cm = forces_from_vortices(u, g, gdot, p)
    return TimeMarchResult(
        ages * dt, dt, p, u, x, g, gdot, G, shed, G + np.cumsum(shed), CL, Cm
    )
