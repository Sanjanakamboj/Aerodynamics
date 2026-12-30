"""Linear vortex panels for 2-D, steady, incompressible potential flow."""

import warnings
from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np
from scipy import linalg


@dataclass(frozen=True)
class PanelResult:
    """Unit chord and speed. Pressure forces include the two faces only.

    gamma is nodal, positive counterclockwise. vt and cp are exterior
    midpoint values. cd_cp is a pressure residual, not viscous drag.
    cm_c4 is positive nose up. source_flux is signed per unit span.
    """

    alpha_deg: float
    cl_circ: float
    cl_cp: float
    cd_cp: float
    cm_c4: float
    te_gap: float
    source_flux: float
    no_penetration_residual: float
    cp: np.ndarray
    vt: np.ndarray
    gamma: np.ndarray
    xm: np.ndarray
    ym: np.ndarray


def _integrals(x, z, length):
    """Signed subtended angle and log distance ratio in the panel frame."""
    angle = np.arctan2(z * length, x * (x - length) + z * z)
    log_r = 0.5 * np.log((x * x + z * z) / ((x - length) ** 2 + z * z))
    return angle, log_r


def _check_intersections(x, y):
    """Reject intersecting non-neighbours, including the virtual TE segment."""
    if np.hypot(x[-1] - x[0], y[-1] - y[0]) > 1e-12:
        x, y = np.append(x, x[0]), np.append(y, y[0])
    dx, dy = np.diff(x), np.diff(y)
    xmin, xmax = np.minimum(x[:-1], x[1:]), np.maximum(x[:-1], x[1:])
    ymin, ymax = np.minimum(y[:-1], y[1:]), np.maximum(y[:-1], y[1:])

    def side(i, j):
        return dx[i] * (y[j] - y[i]) - dy[i] * (x[j] - x[i])

    # Only test segment pairs whose bounding boxes overlap.
    for start in range(0, len(dx), 128):
        rows = slice(start, start + 128)
        i, j = np.nonzero(
            (xmin[rows, None] <= xmax)
            & (xmax[rows, None] >= xmin)
            & (ymin[rows, None] <= ymax)
            & (ymax[rows, None] >= ymin)
        )
        i += start
        keep = (j - i > 1) & (j - i < len(dx) - 1)
        i, j = i[keep], j[keep]
        if np.any(
            (side(i, j) * side(i, j + 1) <= 0) & (side(j, i) * side(j, i + 1) <= 0)
        ):
            raise ValueError("Self-intersecting airfoil contour.")


def _check_contour(x, y):
    if x.ndim != 1 or y.shape != x.shape or x.size < 5:
        raise ValueError("Supply equal 1-D arrays with at least five surface points.")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Surface coordinates must be finite.")
    if np.any(np.hypot(np.diff(x), np.diff(y)) <= 1e-12):
        raise ValueError("Repeated points or vanishing panel length.")
    if np.dot(x, np.roll(y, -1)) <= np.dot(y, np.roll(x, -1)):
        raise ValueError("Use a counterclockwise contour with positive area.")
    # Normal thickness offsets can shift the nose slightly forward of x=0.
    if (
        abs(x.min()) > 0.01
        or abs((x[0] + x[-1]) / 2 - 1) > 1e-5
        or abs((y[0] + y[-1]) / 2) > 1e-5
        or y[0] < y[-1]
    ):
        raise ValueError("Use a unit chord from (0, 0) to (1, 0), upper TE first.")
    if x[1] >= x[0] or x[-2] >= x[-1]:
        raise ValueError(
            "Both faces must terminate at the trailing edge. Omit any base panel."
        )
    _check_intersections(x, y)


class _PanelGeometry:
    """Geometry and endpoint influences for a supplied CCW panel chain."""

    def __init__(self, x, y):
        self.x, self.y = x, y
        dx, dy = np.diff(self.x), np.diff(self.y)
        self.L = np.hypot(dx, dy)
        self.c, self.s = dx / self.L, dy / self.L
        self.nx, self.ny = self.s, -self.c
        self.xm = (self.x[:-1] + self.x[1:]) / 2
        self.ym = (self.y[:-1] + self.y[1:]) / 2
        for value in (
            self.x,
            self.y,
            self.xm,
            self.ym,
            self.c,
            self.s,
            self.L,
            self.ny,
        ):
            value.setflags(write=False)

    def _panel_influences(self):
        """Endpoint weights, vectorized in row blocks to bound temporary storage."""
        m = self.L.size
        normal = np.zeros((m + 1, m + 1))
        tangent = np.zeros((m, m + 1))
        for start in range(0, m, 128):
            rows = slice(start, min(start + 128, m))
            dx = self.xm[rows, None] - self.x[:-1]
            dy = self.ym[rows, None] - self.y[:-1]
            x = dx * self.c + dy * self.s
            z = dy * self.c - dx * self.s
            angle, log_r = _integrals(x, z, self.L)
            # Exterior is the right side (z -> 0-). Each endpoint's
            # tangential self influence is +1/4 at the midpoint.
            i = np.arange(len(x))
            j = i + start
            angle[i, j], log_r[i, j] = -np.pi, 0.0
            x[i, j], z[i, j] = self.L[j] / 2, 0.0

            xi, eta = x / self.L, z / self.L
            ub = (-angle * xi + eta * log_r) / (2 * np.pi)
            wb = (log_r * xi - 1 + eta * angle) / (2 * np.pi)
            ua = -angle / (2 * np.pi) - ub
            wa = log_r / (2 * np.pi) - wb
            # Rotate source-panel components onto the receiving normal/tangent.
            cos_d = self.c[rows, None] * self.c + self.s[rows, None] * self.s
            sin_d = self.s[rows, None] * self.c - self.c[rows, None] * self.s
            for cols, u, w in ((slice(None, -1), ua, wa), (slice(1, None), ub, wb)):
                normal[rows, cols] += u * sin_d - w * cos_d
                tangent[rows, cols] += u * cos_d + w * sin_d
        return normal, tangent


class LinearVortexPanelSolver(_PanelGeometry):
    """Solve once for two unit streams, then superpose at any incidence.

    Input is a simple, chord-normalized CCW surface, upper TE to LE to
    lower TE. For coincident endpoints, retain the two strengths at the
    shared vertex. For a gap, couple the faces with a transmitting sheet.
    Set bridge_te=False only to reproduce the old open-contour diagnostic.
    Set measure_condition=True to compute the raw system's 2-norm condition
    number including the Kutta row and any gap sheet.
    """

    def __init__(
        self, x, y, *, bridge_te: bool = True, measure_condition: bool = False
    ):
        x, y = np.array(x, dtype=float), np.array(y, dtype=float)
        _check_contour(x, y)
        super().__init__(x, y)

        dx_b, dy_b = self.x[0] - self.x[-1], self.y[0] - self.y[-1]
        self.te_gap = float(np.hypot(dx_b, dy_b))
        self.use_base = bridge_te and self.te_gap > 1e-12
        self._sigma_q = self._gamma_q = 0.0
        normal, tangent = self._panel_influences()
        if self.use_base:
            self._fold_base(normal, tangent, dx_b, dy_b)

        # Last equation is the Kutta condition. Solve both RHS together.
        normal[-1, [0, -1]] = 1
        self.condition_number = (
            float(np.linalg.cond(normal)) if measure_condition else None
        )
        rhs = np.zeros((self.L.size + 1, 2))
        rhs[:-1, 0], rhs[:-1, 1] = -self.nx, -self.ny
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", linalg.LinAlgWarning)
                self._strengths = linalg.solve(normal, rhs)
        except (linalg.LinAlgWarning, linalg.LinAlgError) as exc:
            raise ValueError(
                "Ill-conditioned system. Check panel spacing and thickness."
            ) from exc
        self._velocity = tangent @ self._strengths + np.column_stack((self.c, self.s))
        self._residual = (normal @ self._strengths - rhs)[:-1]

    def _fold_base(self, normal, tangent, dx_b, dy_b):
        """Project the trailing-edge velocity onto a lower-to-upper base.

        The gap transmits flow. Its source and vortex densities scale with
        q = (gamma[-1]-gamma[0])/2. There is no solid base collocation row.
        """
        bx, by = dx_b / self.te_gap, dy_b / self.te_gap
        dx_d, dy_d = (self.c[-1] - self.c[0]) / 2, (self.s[-1] - self.s[0]) / 2
        self._sigma_q = dx_d * by - dy_d * bx
        self._gamma_q = dx_d * bx + dy_d * by
        rx, ry = self.xm - self.x[-1], self.ym - self.y[-1]
        angle, log_r = _integrals(rx * bx + ry * by, ry * bx - rx * by, self.te_gap)
        u = (self._sigma_q * log_r - self._gamma_q * angle) / (2 * np.pi)
        w = (self._sigma_q * angle + self._gamma_q * log_r) / (2 * np.pi)
        vx, vy = u * bx - w * by, u * by + w * bx
        for matrix, speed in (
            (normal[:-1], vx * self.nx + vy * self.ny),
            (tangent, vx * self.c + vy * self.s),
        ):
            matrix[:, 0] -= speed / 2
            matrix[:, -1] += speed / 2

    def solve(self, alpha_deg: float) -> PanelResult:
        """Compute midpoint loads and circulation at one angle in degrees."""
        rad = np.deg2rad(float(alpha_deg))
        if not np.isfinite(rad):
            raise ValueError("Incidence must be finite.")
        direction = np.array([np.cos(rad), np.sin(rad)])
        gamma, vt = self._strengths @ direction, self._velocity @ direction
        cp = 1 - vt**2
        q_gap = 0.5 * (gamma[-1] - gamma[0]) * self.te_gap
        circulation = 0.5 * (gamma[:-1] + gamma[1:]) @ self.L + self._gamma_q * q_gap
        fx, fy = -cp * self.nx * self.L, -cp * self.ny * self.L
        cx, cy = fx.sum(), fy.sum()
        ca, sa = direction
        return PanelResult(
            alpha_deg=float(alpha_deg),
            cl_circ=float(-2 * circulation),
            cl_cp=float(cy * ca - cx * sa),
            cd_cp=float(cx * ca + cy * sa),
            cm_c4=float(self.ym @ fx - (self.xm - 0.25) @ fy),
            te_gap=self.te_gap,
            source_flux=float(self._sigma_q * q_gap),
            no_penetration_residual=float(np.max(np.abs(self._residual @ direction))),
            cp=cp,
            vt=vt,
            gamma=gamma,
            xm=self.xm,
            ym=self.ym,
        )

    def solve_many(self, alphas_deg: Iterable[float]) -> list[PanelResult]:
        return [self.solve(a) for a in alphas_deg]
