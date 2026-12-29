"""Shared settings for matched-lift comparison of sections using SU2 and XFOIL."""

from hashlib import sha256

REYNOLDS = (150_000, 200_000, 250_000)
LIFTS = (0.39, 0.44, 0.49, 0.54, 0.59)
SCALES = {"standard": 1.0, "fine": 1.4}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()
