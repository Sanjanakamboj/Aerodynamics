"""Unit-chord geometry ordered from the upper trailing edge around the nose."""

from pathlib import Path

import numpy as np


def _validate_camber(m: float, p: float) -> None:
    if not 0 <= m < 1:
        raise ValueError("Camber m must be a chord fraction in [0, 1).")
    if not 0 <= p < 1 or (m > 0 and p == 0):
        raise ValueError("Use 0 < p < 1 for cambered sections. Only m=0 allows p=0.")


def naca4_camber(xc: np.ndarray, m: float, p: float) -> tuple[np.ndarray, np.ndarray]:
    """Return the exact mean-line ordinate and slope at x/c = xc."""
    _validate_camber(m, p)
    xc = np.asarray(xc, dtype=float)
    if not np.all((0 <= xc) & (xc <= 1)):
        raise ValueError("Mean-line stations must lie in [0, 1].")
    if m == 0.0:
        return np.zeros_like(xc), np.zeros_like(xc)
    span = np.where(xc < p, p, 1.0 - p)
    offset = (xc - p) / span
    return m * (1.0 - offset**2), -2.0 * m * offset / span


def naca4_coords(
    m: float, p: float, t: float, n_per_side: int, sharp_te: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Generate 2*n_per_side cosine panels. The standard profile has a finite gap."""
    if not 0 < t < 1:
        raise ValueError("The panel contour needs a thickness fraction 0 < t < 1.")
    if not isinstance(n_per_side, (int, np.integer)) or n_per_side < 2:
        raise ValueError("n_per_side must be an integer of at least two.")
    xc = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_per_side + 1)))
    yc, dy = naca4_camber(xc, m, p)
    a4 = -0.1036 if sharp_te else -0.1015
    yt = (
        5.0
        * t
        * (
            0.2969 * np.sqrt(xc)
            - 0.1260 * xc
            - 0.3516 * xc**2
            + 0.2843 * xc**3
            + a4 * xc**4
        )
    )
    if sharp_te:
        yt[-1] = 0.0

    # Apply thickness normal to the mean line.
    th = np.arctan(dy)
    xu, yu = xc - yt * np.sin(th), yc + yt * np.cos(th)
    xl, yl = xc + yt * np.sin(th), yc - yt * np.cos(th)
    return np.concatenate([xu[::-1], xl[1:]]), np.concatenate([yu[::-1], yl[1:]])


def load_xlsx_coords(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read x/c and y/c from columns A and B of the first sheet, without resampling."""
    from openpyxl import load_workbook

    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = book.worksheets[0].iter_rows(max_col=2, values_only=True)
        coords = np.asarray(list(rows), dtype=float)
    finally:
        book.close()
    if len(coords) < 5 or not np.isfinite(coords).all():
        raise ValueError(
            "Expected at least five finite coordinate pairs in columns A and B."
        )
    return coords[:, 0], coords[:, 1]


def camber_line_from_surface(
    x: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Estimate a digitized mean line by averaging heights at equal x/c.

    Both surfaces must span the unit chord. For generated NACA sections use
    naca4_camber instead, since the thickness is applied along the normal.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape or x.size < 5 or not np.isfinite([x, y]).all():
        raise ValueError("Expected matching 1D arrays of at least five finite points.")
    le = np.argmin(x)
    xu, yu = x[le::-1], y[le::-1]
    xl, yl = x[le:], y[le:]
    if (
        min(len(xu), len(xl)) < 3
        or np.any(np.diff(xu) <= 0)
        or np.any(np.diff(xl) <= 0)
    ):
        raise ValueError(
            "Each surface needs at least three distinct, ordered stations."
        )
    if x[le] > 0 or min(x[0], x[-1]) < 1:
        raise ValueError("Both digitized surfaces must span x/c = 0 to 1.")
    xc = np.linspace(0.0, 1.0, max(len(xu), len(xl)))
    upper = np.interp(xc, xu, yu)
    lower = np.interp(xc, xl, yl)
    if np.any(upper < lower):
        raise ValueError("Expected upper trailing edge to nose to lower trailing edge.")
    return xc, 0.5 * (upper + lower)
