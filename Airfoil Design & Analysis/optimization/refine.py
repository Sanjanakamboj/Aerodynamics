"""Phase 6 search around RC 596 with one additional leading-edge camber variable."""

from dataclasses import replace

import numpy as np

from geometry_generator.cst import (
    CSTDesign,
    CSTSeed,
    build_cst_design,
    cst_param_bounds,
)

from .cst import POPULATION

# Phase 5 local seed 137, generation 18. Use the original winner.cst, not a DAT fit.
RC596 = CSTDesign(
    name="RC 596",
    au=np.array(
        [
            0.159808432634972,
            0.1783991557262264,
            0.2103707255171472,
            0.18575140393541179,
            0.20040698330413287,
            0.2972395763323161,
        ]
    ),
    al=np.array(
        [
            -0.159808432634972,
            -0.18832938086617868,
            -0.05924640140748173,
            -0.06185119099472262,
            -0.051299875267300746,
            -0.004712088213039478,
        ]
    ),
    te_mid=0.0,
    te_gap=0.0025045043181500743,
    le_weight=0.1481633730417433,
)
REFINE_SEED = CSTSeed(
    RC596.au,
    RC596.al,
    RC596.te_mid,
    RC596.te_gap,
    ref_t=0.12001120099177291,
    rms_error=0.0,
    max_error=0.0,
    le_weight=RC596.le_weight,
)


def refine_search_space(seed, t_min, t_max, rng):
    """Mix local and full-range samples, reflecting thickness near the lower bound."""
    bounds = cst_param_bounds(t_min, t_max) + [(-0.04, 0.04)]
    lo, hi = np.array(bounds).T
    center = np.zeros(len(bounds))
    center[0] = np.clip(seed.ref_t, t_min, t_max)
    pop = rng.uniform(lo, hi, size=(POPULATION, len(bounds)))
    pop[0] = center
    # Every fourth member remains a broad sample. RC 596 is very close to 12%.
    for i, scale in enumerate((0.005, 0.02, 0.08), start=1):
        local = pop[i::4]
        local[:] = center + rng.normal(size=local.shape) * scale * (hi - lo)
        span = t_max - t_min
        if span > 0:
            folded = (local[:, 0] - t_min) % (2 * span)
            local[:, 0] = t_min + np.minimum(folded, 2 * span - folded)
        np.clip(local, lo, hi, out=local)
    return bounds, pop


def build_refinement(seed, params, name):
    """Shift the same nose camber term on both surfaces, preserving thickness."""
    p = np.asarray(params, dtype=float)
    if p.shape != (12,) or not np.isfinite(p).all():
        raise ValueError("Expected 12 finite refinement parameters")
    adjusted = replace(seed, le_weight=seed.le_weight + p[-1])
    return build_cst_design(adjusted, p[:-1], name)
