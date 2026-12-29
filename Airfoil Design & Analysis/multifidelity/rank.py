"""Rank the finalists at fixed lift using paired SU2 drag ratios."""

from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from cfd import LIFTS, REYNOLDS
from cfd.compare import match_polar

from . import ANGLES, DESIGNS

BASE = DESIGNS[0]
CENTER = 200_000
N = len(REYNOLDS) * len(LIFTS)


def _matches(polars, mesh, subsample=False):
    """Retain the planned lift grid even when an entire angle sweep is missing."""
    rows = []
    planned = pd.DataFrame({"alpha": ANGLES})
    res = REYNOLDS if mesh == "standard" else (CENTER,)
    for design, re in product(DESIGNS, res):
        cases = polars[
            (polars.design == design) & (polars.mesh == mesh) & (polars.reynolds == re)
        ]
        sweep = planned.merge(cases, on="alpha", how="left")
        if subsample:
            # Drop only valid half steps. A failed solve still separates two intervals.
            valid = sweep.converged.eq(True).fillna(False) & (sweep.cd > 0)
            valid &= np.isfinite(sweep[["cl", "cd", "cm"]].astype(float)).all(axis=1)
            sweep = sweep[sweep.alpha.isin((0.5, 1, 2, 3, 4)) | ~valid]
        for cl in LIFTS:
            row = {"design": design, "mesh": mesh, "reynolds": re, "cl": cl}
            try:
                pt = match_polar(sweep, cl)
                row.update(pt, status="ok" if abs(pt["cm"]) <= 0.1 else "cm_violation")
            except ValueError as exc:
                row.update(
                    alpha=np.nan,
                    cd=np.nan,
                    cm=np.nan,
                    alpha_low=np.nan,
                    alpha_high=np.nan,
                    status=str(exc),
                )
            rows.append(row)
    data = pd.DataFrame(rows)
    ref = data[(data.design == BASE) & (data.status == "ok")]
    data = data.merge(
        ref[["reynolds", "cl", "cd"]].rename(columns={"cd": "baseline_cd"}),
        how="left",
        on=["reynolds", "cl"],
        validate="many_to_one",
    )
    data.loc[data.baseline_cd.isna() & data.status.eq("ok"), "status"] = (
        "baseline_failed"
    )
    data["cd_ratio"] = data.cd.where(data.status == "ok") / data.baseline_cd
    return data.set_index(["design", "mesh", "reynolds", "cl"])


def _matched(polars, xfoil):
    keys = ["design", "reynolds", "cl"]
    ref = xfoil.set_index(keys)[["alpha", "cd", "cm"]]
    expected = pd.MultiIndex.from_product([DESIGNS, REYNOLDS, LIFTS], names=keys)
    if (
        not ref.index.is_unique
        or len(ref) != len(expected)
        or not np.isfinite(
            ref.reindex(expected).to_numpy(dtype=float, na_value=np.nan)
        ).all()
        or (ref.cd <= 0).any()
    ):
        raise ValueError(
            "Expected one valid XFOIL result for each design and lift condition"
        )
    ref["ratio"] = ref.cd.div(ref.loc[BASE].cd)
    standard = _matches(polars, "standard")
    coarse = _matches(polars, "standard", subsample=True).add_prefix("subsample_")
    data = pd.concat([standard.join(coarse), _matches(polars, "fine")])
    data = data.rename(columns={k: f"cfd_{k}" for k in ("alpha", "cd", "cm")})
    return data.reset_index().join(ref.add_prefix("xfoil_"), on=keys)


def _score(ratios):
    if ratios.count() != N:
        return np.nan
    return (ratios.mean() + ratios.max()) / 2


def _rank(design, data):
    standard = data[data.mesh == "standard"]
    fine = data[data.mesh == "fine"].cd_ratio
    ratios, coarse = standard.cd_ratio, standard.subsample_cd_ratio
    substituted = pd.concat([ratios[standard.reynolds != CENTER], fine])
    score, check, sparse = map(_score, (ratios, substituted, coarse))
    complete = bool(np.isfinite([score, check, sparse]).all())
    win = complete and max(score, check, sparse) < 1
    if not complete:
        status = "incomplete or invalid"
    elif design == BASE:
        status = "reference"
    elif score >= 1:
        status = "no standard gain"
    elif not win:
        status = "gain lost in sensitivity check"
    else:
        status = "passes all scores"
    shift = max(abs(score - check), abs(score - sparse)) if complete else np.nan
    return {
        "design": design,
        "standard_count": ratios.count(),
        "fine_count": fine.count(),
        "subsample_count": coarse.count(),
        "xfoil_score": _score(standard.xfoil_ratio),
        "mean_ratio": ratios.mean(skipna=False),
        "max_ratio": ratios.max(skipna=False),
        "score": score,
        "fine_substitution_score": check,
        "subsample_score": sparse,
        "improved_points": (ratios < 1).sum(),
        "all_points_improved": (ratios < 1).all(),
        "complete": complete,
        "robust_win": win,
        "max_score_shift": shift,
        "small_gain": win and score >= 1 - max(0.01, shift),
        "status": status,
    }


def _plot(data, path):
    fig = Figure(figsize=(11, 5.5))
    axes = fig.subplots(2, 3, sharex=True, sharey=True)
    handles = {}
    for row, design in zip(axes, DESIGNS[1:], strict=True):
        for ax, re in zip(row, REYNOLDS, strict=True):
            subset = data[(data.design == design) & (data.reynolds == re)]
            std = subset[subset.mesh == "standard"]
            fine = subset[subset.mesh == "fine"]
            ax.axhline(0, lw=1, color="#41474f")
            for cases, field, name, style, color in (
                (std, "xfoil_ratio", "XFOIL", "x:", "#818892"),
                (std, "subsample_cd_ratio", "SU2 subsample", "^:", "#c66b0a"),
                (std, "cd_ratio", "SU2 standard", "o-", "#0067a3"),
                (fine, "cd_ratio", "SU2 fine", "s--", "#00825f"),
            ):
                if not cases.empty:
                    (handles[name],) = ax.plot(
                        cases.cl,
                        100 * (1 - cases[field]),
                        style,
                        color=color,
                        ms=4,
                    )
            ax.set(title=f"{design}    Re = {re:,}", xticks=LIFTS)
            ax.grid(color="#dee4eb", lw=0.7)
            ax.spines[["top", "right"]].set_visible(False)
    fig.supylabel("Drag reduction vs RC596 (%)")
    fig.supxlabel("Lift coefficient", y=0.105)
    fig.legend(
        handles.values(), handles.keys(), loc="lower center", ncols=4, frameon=False
    )
    fig.tight_layout(rect=(0.01, 0.09, 1, 1))
    fig.savefig(path, dpi=160)


def _report(rank, matched, winner, failures):
    lines = [
        "# Drag at matched lift",
        "",
        f"**Selected {winner}.**"
        if winner
        else "**Incomplete comparison. No design selected.**",
        "",
        (
            "Each score averages the mean and worst drag ratio to RC596 across 15 conditions. "
            "A challenger must score below 1 on all three CFD checks. The lowest standard "
            "SU2 SST + LM score among those challengers wins. RC596 stays if none pass. "
            "XFOIL provides a separate comparison."
        ),
        "",
        "| Design | Standard | With finer mesh | Fewer angles | XFOIL | Lower drag | All 15 | Result |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for p in rank.itertuples():
        scores = (p.score, p.fine_substitution_score, p.subsample_score, p.xfoil_score)
        cells = " | ".join(f"{s:.6f}" if np.isfinite(s) else "—" for s in scores)
        note = " (small gain)" if p.small_gain else ""
        gains = f"{p.improved_points}/{p.standard_count}" if p.standard_count else "—"
        lines.append(
            f"| {p.design} | {cells} | {gains} "
            f"| {'yes' if p.all_points_improved else 'no'} | {p.status}{note} |"
        )
    if rank.complete.all():
        scores = rank.iloc[1:][["score", "fine_substitution_score", "subsample_score"]]
        gaps = scores.iloc[1] - scores.iloc[0]
        if abs(gaps.score) <= (gaps - gaps.score).abs().max():
            lines.append(
                "\nThe margin between MF1 and MF2 is no larger than its change across "
                "the sensitivity checks. Treat their relative ranking as uncertain."
            )
    lines.extend(
        [
            "",
            (
                "Lower drag counts use valid standard pairs. The finer mesh replaces only the five "
                "Re = 200,000 pairs. The subsample uses 0.5°, 1°, 2°, 3° and 4° on the standard mesh. "
                "Missing brackets and absolute Cm above 0.1 invalidate a pair."
            ),
            "",
            (
                "Small gains are within 1% of the reference score or within the largest observed "
                "score shift. These checks cannot establish grid convergence or experimental accuracy."
            ),
            "",
            "## Valid pairs",
            "",
            f"Unconverged or absent SU2 angle cases total {failures}.",
            "",
            "| Design | Standard | Fine | Subsample |",
            "|---|---|---|---|",
        ]
    )
    for p in rank.itertuples():
        lines.append(
            f"| {p.design} | {p.standard_count}/15 | {p.fine_count}/5 | {p.subsample_count}/15 |"
        )
    for col in ("status", "subsample_status"):
        for reason, count in matched[col].dropna().value_counts().items():
            if reason != "ok":
                lines.append(
                    f"\n{count} × {reason} in {col}. See matched.csv for lift targets."
                )
    return "\n".join(lines) + "\n"


def summarize(out: Path, polars: pd.DataFrame, xfoil: pd.DataFrame) -> str:
    """Write complete diagnostics before failing a comparison with insufficient coverage."""
    out.mkdir(parents=True, exist_ok=True)
    matched = _matched(polars, xfoil)
    rank = pd.DataFrame([_rank(d, matched[matched.design == d]) for d in DESIGNS])
    winner = None
    if rank.complete.iloc[0] and rank.complete.iloc[1:].any():
        passed = rank[rank.robust_win]
        winner = BASE if passed.empty else passed.loc[passed.score.idxmin(), "design"]
    rank["selected"] = rank.design.eq(winner)
    matched.to_csv(out / "matched.csv", index=False)
    rank.to_csv(out / "ranking.csv", index=False)
    failures = (
        len(DESIGNS) * (len(REYNOLDS) + 1) * len(ANGLES)
        - polars.converged.eq(True).sum()
    )
    (out / "summary.md").write_text(
        _report(rank, matched, winner, failures), encoding="utf-8"
    )
    _plot(matched, out / "comparison.png")
    if not winner:
        raise SystemExit(
            "Incomplete reference or no complete challenger. See summary.md."
        )
    return winner
