"""Verify aft-surface loads against the continuous Joukowski pressure field."""

import numpy as np
from scipy.integrate import quad_vec

from airfoil_panel import Joukowski, LinearVortexPanelSolver
from airfoil_panel.loads import integrate_pressure


def joukowski_aft_loads(foil: Joukowski, h: float, alpha_deg: float):
    """Return Cy based on full chord and nose-up Ch based on flap chord.

    Integrate both curved faces from the cut at x/c = h to the cusp. At
    h = 0 this gives the whole section and its leading-edge moment.
    """
    if not 0 <= h < 1:
        raise ValueError("Use a hinge station in [0, 1).")
    cut = float(foil.theta_at_x(h))

    def integrand(theta):
        radius = (1 + foil.e) * np.exp(1j * theta)
        z = radius - foil.e
        dw = 1j * radius * (1 - 1 / z**2) / foil.chord
        arm = foil.coordinates(theta) - h
        cp = 1 - foil.velocity(theta, alpha_deg) ** 2
        # Direct nose-up moment about (h, 0) on the mapped contour.
        dch = -(arm.conjugate() * dw).real / (1 - h) ** 2
        return cp * np.array([dw.real, dch])

    # Increasing theta traces the upper face towards the nose, then the
    # lower face towards the cusp. Omit both arcs forward of the hinge.
    values = np.zeros(2)
    for start, end in ((0, cut), (2 * np.pi - cut, 2 * np.pi)):
        contribution, _, info = quad_vec(
            integrand, start, end, epsabs=1e-12, epsrel=1e-12, full_output=True
        )
        if not info.success:
            raise RuntimeError(info.message)
        values += contribution
    return float(values[0]), float(values[1])


def hinge_benchmark():
    """Compare clipped panel loads with independent quadrature at zero deflection."""
    foil = Joukowski(e=0.09)
    alpha, spacing = 5.0, "sqrt-theta"
    reference = {h: joukowski_aft_loads(foil, h, alpha) for h in (0.70, 0.75, 0.80)}
    rows = []
    for n in (80, 160, 320, 640, 1280):
        x, y = foil.panels(n, spacing)
        cp = LinearVortexPanelSolver(x, y).solve(alpha).cp
        for h, (cy_exact, ch_exact) in reference.items():
            aft = integrate_pressure(x, y, cp, interval=(h, np.inf))
            ch = aft.shift(h, 0.0) / (1 - h) ** 2
            rows.append(
                {
                    "offset": foil.e,
                    "spacing": spacing,
                    "n_panels": n,
                    "alpha_deg": alpha,
                    "h": h,
                    "yh": 0.0,
                    "cy_exact": cy_exact,
                    "cy_panel": aft.cy,
                    "err_cy": abs(aft.cy - cy_exact),
                    "ch_exact": ch_exact,
                    "ch_panel": ch,
                    "err_ch": abs(ch - ch_exact),
                }
            )
    return rows
