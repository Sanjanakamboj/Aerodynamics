"""Time-resolved RC 596 wake study. Unit chord, unit density and unit speed."""

ANGLES = (4, 8, 12, 16, 20)
STALL_ANGLES = tuple(range(12, 21))
SWEEPS = {"overview": ANGLES, "stall": STALL_ANGLES}
SUPPORTED_ANGLES = tuple(sorted(set(ANGLES) | set(STALL_ANGLES)))
RE = 200_000
DT = 0.02
STEPS = 2400
START = 1200
STRIDE = 2
