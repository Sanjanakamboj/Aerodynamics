"""Compare section forces at matched lift, retaining every requested condition."""

from itertools import product
from pathlib import Path
from subprocess import TimeoutExpired
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from aerodynamic_analysis.xfoil_runner import PolarRequest, run_polar
from optimization.refine import RC596

from . import LIFTS, REYNOLDS


def xfoil_reference():
    """Solve each requested RC 596 lift independently with a fresh viscous XFOIL run."""
    rows = []
    with TemporaryDirectory(prefix="rc596-") as tmp:
        path = Path(tmp) / "rc596.dat"
        RC596.geometry().export_dat(path)
        for re, cl in product(REYNOLDS, LIFTS):
            req = PolarRequest(str(path), re, mach=0.044, n_panels=240, max_iter=150)
            try:
                polar = run_polar(req, target_cl=cl)
                if polar is None or len(polar) != 1:
                    raise ValueError("expected one converged point")
                point = polar.iloc[0]
                alpha, lift, cd, cm = map(float, point[["alpha", "CL", "CD", "CM"]])
                # XFOIL prints four decimal places for lift.
                if (
                    not np.isfinite([alpha, lift, cd, cm]).all()
                    or cd <= 0
                    or abs(lift - cl) > 0.000051
                ):
                    raise ValueError("invalid coefficients or missed lift target")
            except (
                RuntimeError,
                OSError,
                TimeoutExpired,
                KeyError,
                TypeError,
                ValueError,
                StopIteration,
            ) as exc:
                raise RuntimeError(
                    f"XFOIL reference failed at Re={re}, Cl={cl}: {exc}"
                ) from exc
            rows.append(
                {
                    "reynolds": re,
                    "cl": cl,
                    "alpha": alpha,
                    "cd": cd,
                    "cm": cm,
                    "top_xtr": point.get("Top_Xtr", np.nan),
                    "bot_xtr": point.get("Bot_Xtr", np.nan),
                }
            )
    return pd.DataFrame(rows)


def match_polar(polar, cl):
    """Interpolate one rising crossing. Failed rows separate adjacent pieces of a polar."""
    if polar.empty:
        raise ValueError("missing_polar")
    if not np.isfinite(cl):
        raise ValueError("invalid_target_cl")
    ordered = polar.sort_values("alpha")
    values = ordered[["alpha", "cl", "cd", "cm"]].to_numpy(dtype=float, na_value=np.nan)
    alpha, lift, drag, _ = values.T
    if not np.isfinite(alpha).all() or (np.diff(alpha) <= 0).any():
        raise ValueError("invalid_or_duplicate_alpha")
    converged = ordered["converged"].eq(True).to_numpy(dtype=bool, na_value=False)
    valid = converged & np.isfinite(values).all(axis=1) & (drag > 0)

    # Count exact samples once, even when they terminate two intervals.
    offset = lift - cl
    offset[np.abs(offset) <= 1e-12] = 0
    exact = np.flatnonzero(valid & (offset == 0))
    signs = np.sign(offset)
    crossing = np.flatnonzero(valid[:-1] & valid[1:] & (signs[:-1] * signs[1:] < 0))
    if len(exact) + len(crossing) > 1:
        raise ValueError("ambiguous_cl")
    if len(exact):
        low = high = exact[0]
        # Reject a sampled hit on a known descending branch, while allowing
        # an isolated exact solve which does not require interpolation.
        neighbors = [i for i in (low - 1, low + 1) if 0 <= i < len(lift) and valid[i]]
        if neighbors and all((lift[i] - lift[low]) * (i - low) < 0 for i in neighbors):
            raise ValueError("descending_cl")
        point = values[low]
    elif len(crossing):
        low = crossing[0]
        high = low + 1
        if lift[high] < lift[low]:
            raise ValueError("descending_cl")
        fraction = (cl - lift[low]) / (lift[high] - lift[low])
        point = values[low] + fraction * (values[high] - values[low])
    else:
        raise ValueError("unbracketed_cl")
    return {
        "alpha": float(point[0]),
        "cd": float(point[2]),
        "cm": float(point[3]),
        "alpha_low": float(alpha[low]),
        "alpha_high": float(alpha[high]),
    }


def compare(polars, reference):
    """Return one row per mesh and reference point. All differences are CFD minus XFOIL."""
    if reference.duplicated(["reynolds", "cl"]).any():
        raise ValueError("Duplicate XFOIL reference condition")
    values = reference[["alpha", "cl", "cd", "cm"]].to_numpy(
        dtype=float, na_value=np.nan
    )
    if not np.isfinite(values).all() or (reference.cd <= 0).any():
        raise ValueError("Invalid XFOIL reference")
    rows = []
    for mesh, ref in product(polars.mesh.unique(), reference.itertuples(index=False)):
        row = {
            "mesh": mesh,
            "reynolds": ref.reynolds,
            "cl": ref.cl,
            "cfd_alpha": np.nan,
            "cfd_cd": np.nan,
            "cfd_cm": np.nan,
            "alpha_low": np.nan,
            "alpha_high": np.nan,
            "xfoil_alpha": ref.alpha,
            "xfoil_cd": ref.cd,
            "xfoil_cm": ref.cm,
            "delta_cd": np.nan,
            "delta_cd_pct": np.nan,
            "delta_alpha": np.nan,
            "delta_cm": np.nan,
            "status": "ok",
        }
        polar = polars[(polars.mesh == mesh) & (polars.reynolds == ref.reynolds)]
        try:
            point = match_polar(polar, ref.cl)
        except ValueError as exc:
            row["status"] = str(exc)
        else:
            for field in ("alpha", "cd", "cm"):
                row[f"cfd_{field}"] = point[field]
                row[f"delta_{field}"] = point[field] - getattr(ref, field)
            row["delta_cd_pct"] = 100 * row["delta_cd"] / ref.cd
            row["alpha_low"] = point["alpha_low"]
            row["alpha_high"] = point["alpha_high"]
        rows.append(row)
    return pd.DataFrame(rows)
