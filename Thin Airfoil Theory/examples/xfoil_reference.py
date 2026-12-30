"""Optional numerical reference. Run manually with python -m examples.xfoil_reference."""

import math
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from examples.validation import DATA, force_data
from examples.verify_panel import write_csv


def polar_input(section, alpha, *, re=None, mach=None):
    """One target per XFOIL run. Accumulate only the final requested angle."""
    if section not in ("NACA0012", "NACA2412"):
        raise ValueError("Expected a study section.")
    alpha = float(alpha)
    if not math.isfinite(alpha) or round(alpha, 3) != alpha:
        raise ValueError("PACC writes angles to three decimal places.")
    commands = ["PLOP", "G", "", f"NACA {section[4:]}", "OPER"]
    if re is not None:
        re, mach = float(re), float(mach)
        if not (math.isfinite(re) and re > 0 and 0 <= mach < 1):
            raise ValueError("Invalid viscous conditions.")
        commands += [
            f"VISC {re:.0f}",
            f"MACH {mach}",
            "VPAR",
            "N 9",
            "XTR 0.05 0.05",
            "",
            "ITER 100",
        ]
        # Initialize at 0 and work towards the target in 1° steps through
        # at most 12°. Avoid propagating a failed high-angle solution.
        sign = 1 if alpha >= 0 else -1
        for a in range(min(13, math.ceil(abs(alpha)))):
            commands.append(f"ALFA {sign * a}")
    commands += ["PACC", "polar.dat", "", f"ALFA {alpha:.3f}", "PACC", "", "QUIT", ""]
    return "\n".join(commands)


def polar_point(text, section, alpha):
    """A successful process exit does not guarantee convergence or a saved point."""
    header = " ".join(text.split())
    if (
        "XFOIL Version 6.99" not in header
        or f"polar for: NACA {section[4:]}" not in header
    ):
        raise ValueError("Expected XFOIL 6.99 and the requested section.")
    for line in text.splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        try:
            angle, cl, _, _, cm = map(float, fields[:5])
        except ValueError:
            continue
        if angle == alpha and math.isfinite(cl) and math.isfinite(cm):
            return cl, cm
    return None


def solve(section, alpha, **conditions):
    deck = polar_input(section, alpha, **conditions)
    with TemporaryDirectory() as work:
        try:
            result = subprocess.run(
                ["xfoil"],
                cwd=work,
                input=deck,
                text=True,
                timeout=30,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
            )
        except subprocess.TimeoutExpired:
            return None
        path = Path(work, "polar.dat")
        if result.returncode or not path.exists():
            return None
        return polar_point(path.read_text(encoding="ascii"), section, alpha)


def reference_row(row):
    series, section, alpha = row["series"], row["section"], row["alpha_deg"]
    inviscid = solve(section, alpha)
    if inviscid is None:
        raise RuntimeError(f"Missing inviscid polar point for {section} at {alpha}°.")
    viscous = None
    status = "not_requested"
    if series in ("ladson120", "wsu"):
        viscous = solve(section, alpha, re=row["re"], mach=row["mach"])
        status = "ok" if viscous is not None else "failed"
    return {
        "series": series,
        "section": section,
        "alpha_deg": alpha,
        "cl_xfoil": inviscid[0],
        "cm_xfoil": inviscid[1],
        "cl_viscous": viscous[0] if viscous else None,
        "cm_viscous": viscous[1] if viscous else None,
        "viscous_status": status,
    }


def run(path=DATA / "xfoil" / "reference.csv"):
    rows = [reference_row(row) for row in force_data()]
    path.parent.mkdir(parents=True, exist_ok=True)
    write_csv(path, rows)
    print(f"{len(rows)} inviscid reference points")
    print(Counter((r["series"], r["viscous_status"]) for r in rows))


if __name__ == "__main__":
    run()
