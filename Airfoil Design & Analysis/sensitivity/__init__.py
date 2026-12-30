"""RC 596 time-step study using the exact SU2 mesh from Actions run 52770229750."""

from pathlib import Path

from unsteady import ONSET_ANGLES

ANGLES = tuple(a for a in ONSET_ANGLES if 11.75 <= a <= 13)
RATES = (50, 75, 100)
WINDOWS = ((24, 48), (48, 72), (24, 72))
MESH_SHA256 = "1b944acb8896f425fa0e45c915d6cbd332224323ea58ad6856e6adbe8cab22bf"
GEOM_SHA256 = "efb978d6fdbf44fe50097c2b15ccebeb00bac08cc6675ba952bf75388e47a457"


def case_dir(root: Path, rate: int, angle: float) -> Path:
    """Use the same canonical names as the GitHub Actions matrix."""
    if angle not in ANGLES or rate not in RATES:
        raise ValueError("Unsupported angle or rate")
    return root / f"r{rate}-a{angle:g}"
