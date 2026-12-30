"""Time-resolved RC 596 wake study. Unit chord, unit density and unit speed."""


def _quarter_window(start, end):
    # Exact binary fractions. Preserve integer tags for whole degrees in Actions.
    return tuple(q // 4 if q % 4 == 0 else q / 4 for q in range(4 * start, 4 * end + 1))


ANGLES = (4, 8, 12, 16, 20)
STALL_ANGLES = tuple(range(12, 21))
QUARTER_WINDOWS = (_quarter_window(13, 15), _quarter_window(16, 17))
QUARTER_ANGLES = QUARTER_WINDOWS[0] + QUARTER_WINDOWS[1]
ONSET_ANGLES = _quarter_window(8, 13)
SWEEPS = {
    "overview": ANGLES,
    "stall": STALL_ANGLES,
    "quarter": QUARTER_ANGLES,
    "onset": ONSET_ANGLES,
}
SUPPORTED_ANGLES = tuple(sorted(set().union(*SWEEPS.values())))
RE = 200_000
DT = 0.02
STEPS = 2400
START = 1200
STRIDE = 2
