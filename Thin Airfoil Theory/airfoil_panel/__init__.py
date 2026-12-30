"""Unit-chord, two-dimensional airfoil analysis."""

from .cylinder import verify_cylinder
from .geometry import (
    camber_line_from_surface,
    load_xlsx_coords,
    naca4_camber,
    naca4_coords,
)
from .joukowski import Joukowski
from .loads import FlapSection, Loads, integrate_bins, integrate_pressure, match_cl
from .panel import LinearVortexPanelSolver, PanelResult
from .thin_airfoil import (
    ThinAirfoilResult,
    thin_airfoil_from_surface,
    thin_airfoil_naca4,
    thin_airfoil_sampled,
)

__all__ = [
    "FlapSection",
    "Joukowski",
    "LinearVortexPanelSolver",
    "Loads",
    "PanelResult",
    "ThinAirfoilResult",
    "camber_line_from_surface",
    "integrate_bins",
    "integrate_pressure",
    "load_xlsx_coords",
    "match_cl",
    "naca4_camber",
    "naca4_coords",
    "thin_airfoil_from_surface",
    "thin_airfoil_naca4",
    "thin_airfoil_sampled",
    "verify_cylinder",
]
