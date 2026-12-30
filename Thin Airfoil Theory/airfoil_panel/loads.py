"""Section loads on the original unit chord. Moments are positive nose up."""

from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .panel import LinearVortexPanelSolver, PanelResult


@dataclass(frozen=True)
class DimensionalLoads:
    """Section forces [N/m] and moment [N m/m] per unit span."""

    fx: float
    fy: float
    m: float


@dataclass(frozen=True)
class Loads:
    """Force coefficients along and normal to the chord, and moment about its nose."""

    cx: float
    cy: float
    cm_le: float

    def __add__(self, other: Loads) -> Loads:
        return Loads(self.cx + other.cx, self.cy + other.cy, self.cm_le + other.cm_le)

    def shift(self, x_ref: float, y_ref: float = 0.0) -> float:
        """Moment coefficient at (x_ref, y_ref) in chord fractions."""
        return self.cm_le + x_ref * self.cy - y_ref * self.cx

    @property
    def x_cp(self) -> float | None:
        """Chord intercept of the force line. A pure couple has no intercept."""
        return None if abs(self.cy) <= 1e-12 else -self.cm_le / self.cy

    def lift(self, alpha_deg: float) -> float:
        a = math.radians(alpha_deg)
        return self.cy * math.cos(a) - self.cx * math.sin(a)

    def drag(self, alpha_deg: float) -> float:
        a = math.radians(alpha_deg)
        return self.cx * math.cos(a) + self.cy * math.sin(a)

    def dimensional(
        self, q: float, c: float, x_ref: float = 0.0, y_ref: float = 0.0
    ) -> DimensionalLoads:
        if not (math.isfinite(q) and q >= 0 and math.isfinite(c) and c > 0):
            raise ValueError(
                "Use finite nonnegative dynamic pressure and positive chord."
            )
        return DimensionalLoads(
            q * c * self.cx, q * c * self.cy, q * (c**2) * self.shift(x_ref, y_ref)
        )

    def spar_split(
        self, x_front: float = 0.2, x_rear: float = 0.65
    ) -> tuple[float, float]:
        """Statically equivalent normal loads on two lines at y/c=0."""
        if not 0 <= x_front < x_rear <= 1:
            raise ValueError("Use ordered spar stations on the chord.")
        dx = x_rear - x_front
        return self.shift(x_rear) / dx, -self.shift(x_front) / dx


def _validate_surface(
    x: Sequence[float],
    y: Sequence[float],
    cp: Sequence[float],
    s: Sequence[float] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    xa, ya, cpa = (
        np.asarray(x, dtype=float),
        np.asarray(y, dtype=float),
        np.asarray(cp, dtype=float),
    )
    sa = xa if s is None else np.asarray(s, dtype=float)
    if xa.ndim != 1 or ya.shape != xa.shape or sa.shape != xa.shape or xa.size < 2:
        raise ValueError("x, y, s must be 1D arrays of equal length >= 2")
    if cpa.ndim != 1 or cpa.size != xa.size - 1:
        raise ValueError("cp must have length len(x) - 1")
    if not (
        np.all(np.isfinite(xa))
        and np.all(np.isfinite(ya))
        and np.all(np.isfinite(sa))
        and np.all(np.isfinite(cpa))
    ):
        raise ValueError("x, y, s, cp must be finite")
    return xa, ya, cpa, sa


def integrate_pressure(
    x: Sequence[float],
    y: Sequence[float],
    cp: Sequence[float],
    *,
    s: Sequence[float] | None = None,
    interval: tuple[float, float] = (-np.inf, np.inf),
) -> Loads:
    """Integrate constant panel pressures on a CCW surface, upper TE first.

    Use x/c, y/c on the original chord. Clip in material coordinate s, with
    s=x/c by default. A constant-s panel belongs to exactly one [a,b) interval.
    The pressure force acts through the midpoint of each retained subsegment.
    """
    xa, ya, cpa, sa = _validate_surface(x, y, cp, s)
    a, b = interval
    if math.isnan(a) or math.isnan(b) or a > b:
        raise ValueError("interval must satisfy a <= b with non-NaN bounds")
    if a == b:
        return Loads(0.0, 0.0, 0.0)
    dx, dy, ds = np.diff(xa), np.diff(ya), np.diff(sa)
    x0, y0, s0 = xa[:-1], ya[:-1], sa[:-1]
    t0, t1 = np.zeros_like(ds), np.zeros_like(ds)
    pos, neg, zero = ds > 0.0, ds < 0.0, ds == 0.0
    t0[pos] = np.clip((a - s0[pos]) / ds[pos], 0.0, 1.0)
    t1[pos] = np.clip((b - s0[pos]) / ds[pos], 0.0, 1.0)
    t0[neg] = np.clip((b - s0[neg]) / ds[neg], 0.0, 1.0)
    t1[neg] = np.clip((a - s0[neg]) / ds[neg], 0.0, 1.0)
    t1[zero] = np.where((s0[zero] >= a) & (s0[zero] < b), 1.0, 0.0)
    dt = np.maximum(0.0, t1 - t0)
    tm = 0.5 * (t0 + t1)
    dcx = -cpa * (dt * dy)
    dcy = cpa * (dt * dx)
    dcm0 = (y0 + tm * dy) * dcx - (x0 + tm * dx) * dcy
    return Loads(float(dcx.sum()), float(dcy.sum()), float(dcm0.sum()))


def integrate_bins(
    x: Sequence[float],
    y: Sequence[float],
    cp: Sequence[float],
    edges: Sequence[float],
    *,
    s: Sequence[float] | None = None,
) -> list[Loads]:
    """Sum the full surface, including small nose and tail offsets in the end bins."""
    e = np.asarray(edges, dtype=float)
    if (
        e.ndim != 1
        or e.size < 2
        or e[0] != 0
        or e[-1] != 1
        or not np.all(np.diff(e) > 0)
    ):
        raise ValueError("Use strictly increasing bin edges from 0 to 1.")
    bounds = np.concatenate(([-np.inf], e[1:-1], [np.inf]))
    return [
        integrate_pressure(x, y, cp, s=s, interval=(lo, hi))
        for lo, hi in itertools.pairwise(bounds)
    ]


@dataclass(frozen=True)
class FlapResult:
    alpha_deg: float
    solver_result: PanelResult
    total: Loads
    flap: Loads
    ch: float


class FlapSection:
    """Sealed flap with a smooth transition on the fixed side of the hinge.

    Coordinates and incidence use the original unit chord. Positive deflection
    moves the trailing edge down. Only the outer skin at original x/c >= h
    contributes to the hinge load. The internal cut has zero gauge pressure.
    """

    def __init__(
        self,
        x_ref: Sequence[float],
        y_ref: Sequence[float],
        h: float,
        yh: float,
        delta_deg: float,
        *,
        seal_width: float = 0.05,
    ) -> None:
        xr, yr = np.array(x_ref, dtype=float), np.array(y_ref, dtype=float)
        if (
            xr.ndim != 1
            or yr.shape != xr.shape
            or xr.size < 4
            or not (np.all(np.isfinite(xr)) and np.all(np.isfinite(yr)))
        ):
            raise ValueError(
                "x_ref, y_ref must be finite 1D arrays of equal length >= 4"
            )
        if max(abs(complex(xr[i] - 1, yr[i])) for i in (0, -1)) > 1e-10:
            raise ValueError("Use a sharp trailing edge at (1,0).")
        if not (
            0 < seal_width <= h < 1 and math.isfinite(yh) and math.isfinite(delta_deg)
        ):
            raise ValueError(
                "Use finite hinge coordinates and deflection with 0 < seal width <= h < 1."
            )
        self.x_ref = xr
        self.h, self.yh = h, yh
        u = np.clip((xr - (h - seal_width)) / seal_width, 0.0, 1.0)
        w = u * u * (3.0 - 2.0 * u)
        zh = complex(h, yh)
        z_def = zh + (xr + 1j * yr - zh) * np.exp(-1j * w * math.radians(delta_deg))
        t = 0.5 * (z_def[0] + z_def[-1])
        if abs(t) <= 1e-12:
            raise ValueError("Degenerate deflected trailing-edge vector")
        # Normalise only for the solver. Transform the incident stream as well.
        self.chord_ratio = abs(t)
        z_norm = z_def / t
        self.x, self.y = z_def.real.copy(), z_def.imag.copy()
        for a in (self.x_ref, self.x, self.y):
            a.setflags(write=False)
        self.te_angle_deg = math.degrees(math.atan2(t.imag, t.real))
        self._solver = LinearVortexPanelSolver(z_norm.real, z_norm.imag)

    def solve(self, alpha_deg: float) -> FlapResult:
        res = self._solver.solve(alpha_deg - self.te_angle_deg)
        total = integrate_pressure(self.x, self.y, res.cp)
        flap = integrate_pressure(
            self.x, self.y, res.cp, s=self.x_ref, interval=(self.h, np.inf)
        )
        cf = 1.0 - self.h
        return FlapResult(
            alpha_deg, res, total, flap, flap.shift(self.h, self.yh) / (cf * cf)
        )


def match_cl(
    section: FlapSection | LinearVortexPanelSolver,
    cl_target: float,
    bracket: tuple[float, float] = (-15.0, 15.0),
) -> float:
    """Return incidence in degrees at the requested pressure-integrated lift."""
    lo, hi = bracket
    if not np.isfinite([lo, hi, cl_target]).all() or lo >= hi:
        raise ValueError("Use a finite target and an increasing bracket.")

    def residual(alpha):
        r = section.solve(alpha)
        cl = r.total.lift(alpha) if isinstance(r, FlapResult) else r.cl_cp
        return cl - cl_target

    return float(brentq(residual, lo, hi, xtol=1e-11))
