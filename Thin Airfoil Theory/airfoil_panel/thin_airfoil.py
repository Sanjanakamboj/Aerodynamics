"""Glauert coefficients for an exact NACA mean line or sampled slopes."""

from dataclasses import dataclass

import numpy as np

from .geometry import _validate_camber, camber_line_from_surface


@dataclass(frozen=True)
class ThinAirfoilResult:
    a0: float
    a1: float
    a2: float
    alpha_l0_deg: float
    cl: float
    cm_c4: float

    @property
    def x_cp(self) -> float | None:
        """Centre of pressure x/c from the nose, undefined at zero lift."""
        if abs(self.cl) <= 1e-14:
            return None
        return 0.25 - self.cm_c4 / self.cl


def _assemble(alpha_deg: float, k0: float, k1: float, k2: float) -> ThinAirfoilResult:
    if not np.isfinite(alpha_deg):
        raise ValueError("Incidence must be finite.")
    a0 = float(np.deg2rad(alpha_deg) - k0)
    return ThinAirfoilResult(
        a0=a0,
        a1=float(2 * k1),
        a2=float(2 * k2),
        alpha_l0_deg=float(np.rad2deg(k0 - k1)),
        cl=float(2 * np.pi * (a0 + k1)),
        cm_c4=float(0.5 * np.pi * (k2 - k1)),
    )


def _fore_integrals(m: float, p: float) -> np.ndarray:
    """Integrate (dyc/dx) cos(nθ) from the nose to peak camber, n = 0, 1, 2."""
    theta = 2 * np.arcsin(np.sqrt(p))
    s, c = np.sin(theta), 1.0 - 2.0 * p
    # dyc/dx = (m/p²) (cos θ - c) on this interval.
    return (m / p**2) * np.array([s - theta * c, (theta - s * c) / 2, s**3 / 3])


def thin_airfoil_naca4(m: float, p: float, alpha_deg: float) -> ThinAirfoilResult:
    """Evaluate the first three coefficients exactly for the NACA four-digit mean line."""
    _validate_camber(m, p)
    if m == 0.0:
        return _assemble(alpha_deg, 0.0, 0.0, 0.0)
    fore = _fore_integrals(m, p)
    # Under θ -> π - θ the aft slope reverses and cos(nθ) picks up (-1)^n.
    aft = _fore_integrals(m, 1.0 - p) * [-1, 1, -1]
    return _assemble(alpha_deg, *((fore + aft) / np.pi))


def thin_airfoil_sampled(
    theta: np.ndarray, dyc_dx: np.ndarray, alpha_deg: float
) -> ThinAirfoilResult:
    """Integrate mean-line slopes sampled at θ in radians, x/c = (1 - cos θ)/2."""
    th, dy = np.asarray(theta, dtype=float), np.asarray(dyc_dx, dtype=float)
    if (
        th.ndim != 1
        or th.shape != dy.shape
        or th.size < 3
        or not np.isfinite([th, dy]).all()
    ):
        raise ValueError(
            "Expected matching 1D arrays of at least three finite samples."
        )
    if (
        th[0] != 0
        or not np.isclose(th[-1], np.pi, atol=1e-12, rtol=0)
        or np.any(np.diff(th) <= 0)
    ):
        raise ValueError("Theta must increase strictly from 0 to pi radians.")
    kappa = [np.trapezoid(dy * np.cos(n * th), th) / np.pi for n in range(3)]
    return _assemble(alpha_deg, *kappa)


def thin_airfoil_from_surface(
    x: np.ndarray, y: np.ndarray, alpha_deg: float, n_theta: int = 400
) -> ThinAirfoilResult:
    """Use finite differences on a digitized mean line and integrate through both endpoints."""
    if not isinstance(n_theta, (int, np.integer)) or n_theta < 3:
        raise ValueError("n_theta must be an integer of at least three.")
    xc, yc = camber_line_from_surface(x, y)
    theta = np.linspace(0, np.pi, n_theta)
    slope = np.interp(0.5 * (1 - np.cos(theta)), xc, np.gradient(yc, xc))
    return thin_airfoil_sampled(theta, slope, alpha_deg)
