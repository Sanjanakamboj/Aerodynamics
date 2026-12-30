"""Exact symmetric Joukowski section, unit physical chord and freestream speed."""

from dataclasses import dataclass

import numpy as np

SPACINGS = ("uniform-theta", "sqrt-theta", "cosine-x", "uniform-x")


@dataclass(frozen=True)
class Joukowski:
    """Map a circle of radius 1+e about (-e,0) through w = z + 1/z."""

    e: float = 0.09

    def __post_init__(self):
        if not np.isfinite(self.e) or self.e <= 0:
            raise ValueError(
                "Use a positive, finite circle offset for a thick section."
            )

    @property
    def chord(self):
        """Chord before rescaling. The real-axis intercepts are 2 and -h-1/h."""
        h = 1 + 2 * self.e
        return 2 + h + 1 / h

    def coordinates(self, theta):
        """Complex coordinates with theta increasing from the upper trailing edge."""
        z = -self.e + (1 + self.e) * np.exp(1j * np.asarray(theta, dtype=float))
        return 1 + (z + 1 / z - 2) / self.chord

    def theta_at_x(self, x):
        """Invert x/c on the upper face. Reflect as 2*pi-theta for the lower face."""
        x = np.asarray(x, dtype=float)
        if not np.all((x >= 0) & (x <= 1)):
            raise ValueError("Chord positions must lie in [0, 1].")
        # For q=Re(z), |z|²=h-2eq and Re(w)=q+q/(h-2eq).
        # Rationalize the smaller quadratic root to avoid cancellation at q=0.
        h = 1 + 2 * self.e
        u = 2 + (x - 1) * self.chord
        b = h + 1 + 2 * self.e * u
        q = 2 * h * u / (b + np.sqrt(b * b - 8 * self.e * h * u))
        th = np.arccos(np.clip((q + self.e) / (1 + self.e), -1, 1))
        return np.where(x == 0, np.pi, np.where(x == 1, 0, th))

    def panels(self, n, spacing="uniform-theta"):
        """Return n straight panels. Mirroring ensures a common nose and cusp."""
        if not isinstance(n, (int, np.integer)) or n < 4 or n % 2:
            raise ValueError("Use an even total panel count of at least four.")
        u = np.linspace(0, 1, n // 2 + 1)
        if spacing == "uniform-theta":
            theta = np.pi * u
        elif spacing == "sqrt-theta":
            theta = np.pi * np.sqrt(u)
        elif spacing == "cosine-x":
            theta = self.theta_at_x(0.5 * (1 + np.cos(np.pi * u)))
        elif spacing == "uniform-x":
            theta = self.theta_at_x(1 - u)
        else:
            raise ValueError(f"Unknown spacing {spacing!r}. Choose from {SPACINGS}.")
        upper = self.coordinates(theta)
        upper[0], upper[-1] = 1, 0
        points = np.concatenate((upper, upper[-2::-1].conjugate()))
        return points.real, points.imag

    def velocity(self, theta, alpha_deg):
        """Signed velocity along the contour, with the Kutta zero cancelled."""
        theta = np.asarray(theta, dtype=float)
        if not np.all((theta >= 0) & (theta <= 2 * np.pi)) or not np.isfinite(
            alpha_deg
        ):
            raise ValueError("Use theta in [0,2*pi] and finite incidence in degrees.")
        r = 1 + self.e
        z = r * np.exp(1j * theta) - self.e
        return (
            -2
            * np.cos(0.5 * theta - np.deg2rad(alpha_deg))
            * abs(z) ** 2
            / (r * abs(z + 1))
        )

    def loads(self, alpha_deg):
        """Return exact CL, CD and nose-up Cm about c/4 (Blasius moment)."""
        if not np.isfinite(alpha_deg):
            raise ValueError("Incidence must be finite.")
        a = np.deg2rad(alpha_deg)
        e, c = self.e, self.chord
        cl = 8 * np.pi * (1 + e) * np.sin(a) / c
        cm = -4 * np.pi * e**2 * (2 + e) * np.sin(2 * a) / ((1 + 2 * e) * c**2)
        return float(cl), 0.0, float(cm)
