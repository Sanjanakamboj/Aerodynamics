"""Pair the transition sweep with the archived fully turbulent RC 596 run."""

from pathlib import Path

import numpy as np
import pandas as pd

from cfd import digest

from . import QUARTER_ANGLES, QUARTER_WINDOWS
from .analysis import UNRELIABLE

SST_RUN = 52715988221
BASELINE = Path(__file__).with_name(f"sst-quarter-{SST_RUN}.csv")
SST_SHA256 = "037d0967240913a958ee9e0e2ed24e15fedaa6623d62954261dc5fe32bca8b57"
MATCH = (
    "geometry_sha256",
    "reynolds",
    "dt",
    "steps",
    "discarded",
    "stride",
    "frames",
    "nodes",
    "elements",
)
FORCES = ("cl_mean", "cd_mean", "cl_std")


def _validated(frame):
    if "angle" not in frame or tuple(sorted(frame.angle)) != QUARTER_ANGLES:
        raise ValueError("Expected each quarter-degree case exactly once")
    df = frame.set_index("angle").sort_index()
    numeric = [*FORCES, "max_log_rms_flow", "fraction_meeting_target"]
    required = {*numeric, *MATCH, "diagnosis", "dominant_st"}
    if not required.issubset(df.columns) or df.diagnosis.isna().any():
        raise ValueError("Missing sweep metadata or results")
    df["dominant_st"] = pd.to_numeric(df.dominant_st)
    peaks = df.dominant_st.dropna()
    if (
        not np.isfinite(df[numeric].to_numpy(float)).all()
        or not np.isfinite(peaks).all()
        or (peaks <= 0).any()
        or (df.cd_mean <= 0).any()
        or (df.cl_std < 0).any()
        or not df.fraction_meeting_target.between(0, 1).all()
    ):
        raise ValueError("Invalid quarter-degree sweep metrics")
    df["reliable"] = (
        df.diagnosis.ne(UNRELIABLE)
        & (df.max_log_rms_flow <= -5)
        & (df.fraction_meeting_target >= 0.90)
    )
    return df


def _summary(name, df):
    if not df.reliable.all():
        bad = ", ".join(f"{a:g}°" for a in df.index[~df.reliable])
        return f"| {name} | Withheld | Check inner convergence at {bad} |"
    peak = df.cl_mean.max()
    angles = df.index[df.cl_mean == peak]
    lift = f"{peak:.5f} at " + ", ".join(f"{a:g}°" for a in angles)
    if len(angles) > 1 or any(angles[0] in (w[0], w[-1]) for w in QUARTER_WINDOWS):
        lift += " (stall unresolved)"
    hits = df.dominant_st.dropna()
    wake = "None resolved"
    if not hits.empty:
        first = hits.index[0]
        wake = f"{first:g}° (St = {hits.iloc[0]:.4f})"
        if first == QUARTER_ANGLES[0]:
            wake += " (possibly earlier)"
        elif first == QUARTER_WINDOWS[1][0]:
            wake += " (after the sampling gap)"
        if df.loc[first:, "dominant_st"].isna().any():
            wake += " (intermittent across angles)"
    return f"| {name} | {lift} | {wake} |"


def compare_quarter(root, records):
    """Check the historical SST reference and report matched LM minus SST deltas."""
    if digest(BASELINE) != SST_SHA256:
        raise ValueError("Unexpected SST reference file")
    if not all(r.get("model") == "lm" for r in records):
        raise ValueError("Expected only SST + LM cases")
    sst = _validated(pd.read_csv(BASELINE, float_precision="round_trip"))
    lm = _validated(pd.DataFrame(records))
    for key in MATCH:
        if not lm[key].eq(sst[key]).all():
            raise ValueError(f"SST and LM differ in {key}")

    paired = pd.DataFrame({"sst_reliable": sst.reliable, "lm_reliable": lm.reliable})
    paired["reliable"] = sst.reliable & lm.reliable
    for field in (*FORCES, "dominant_st"):
        paired[f"sst_{field}"] = sst[field]
        paired[f"lm_{field}"] = lm[field]
        paired[f"delta_{field}"] = (lm[field] - sst[field]).where(paired.reliable)
    paired.to_csv(root / "sst-vs-lm.csv")
    return [
        "## Transition sensitivity across all sampled angles",
        "",
        "| Model | Highest sampled mean CL | First persistent peak in lift and both probes |",
        "|---|---|---|",
        _summary(
            f"[SST](https://github.com/Sanjanakamboj/Aerodynamics/actions/runs/{SST_RUN})",
            sst,
        ),
        _summary("SST + LM", lm),
        "",
        (
            "No cases lie between 15° and 16°. Sampled peaks cannot locate exact onset. "
            "The deltas in `sst-vs-lm.csv` subtract SST from SST + LM. "
            "A frequency difference requires a shared peak in each model."
        ),
    ]
