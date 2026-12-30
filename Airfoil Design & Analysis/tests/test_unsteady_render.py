"""Verify that synchronized snapshots produce a decodable, moving movie."""

import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from unsteady import ONSET_ANGLES, QUARTER_ANGLES, STALL_ANGLES, SUPPORTED_ANGLES
from unsteady.render import comparison_movie, render


def _sample():
    x, y = np.linspace(-0.28, 2.8, 240), np.linspace(-0.51, 0.7, 100)
    times = np.arange(0, 1.0, 0.04) + 8
    t = np.arange(0, 9.01, 0.02)
    history = pd.DataFrame(
        {"time": t, "CL": 0.8 + 0.3 * np.sin(12 * t), "CD": 0.2 + 0.04 * np.cos(14 * t)}
    )
    body = np.array([[0, 0], [0.22, 0.04], [1, 0], [0.22, -0.04]])
    rows, cols = y[:, None], x[None, :]
    wake = np.zeros((len(times), len(y), len(x)))
    for k in range(6):
        dx = cols[None, :, :] - 1.0 - 0.35 * k - (times - 8)[:, None, None] * 0.7
        dy = rows - 0.1 * (-1) ** k
        wake += (-1) ** k * 18 * np.exp(-55 * (dx**2 + dy**2))
    return x, y, wake, times, body, history


def test_frame_times(tmp_path):
    x, y, wake, times, body, history = _sample()
    with pytest.raises(ValueError, match="Force history"):
        render(tmp_path, 20, x, y, wake, times, body, history[:-25])
    with pytest.raises(ValueError, match="increasing"):
        render(tmp_path, 20, x, y, wake, times[::-1], body, history)
    with pytest.raises(ValueError, match="axes"):
        render(tmp_path, 20, x, y, wake[:-1], times, body, history)


def test_onset_panels(tmp_path, monkeypatch):
    calls = []

    def record(root, angles, name, label):
        calls.append((angles, name, label))

    monkeypatch.setattr("unsteady.render._comparison_panel", record)
    comparison_movie(tmp_path, ONSET_ANGLES, model="lm")
    assert [a for angles, _, _ in calls for a in angles] == list(ONSET_ANGLES)
    assert [(len(group), name, label) for group, name, label in calls] == [
        (9, "comparison-1.mp4", "SST + LM"),
        (6, "comparison-2.mp4", "SST + LM"),
        (6, "comparison-3.mp4", "SST + LM"),
    ]


def test_movie(tmp_path):
    ffmpeg = shutil.which(os.getenv("FFMPEG", "ffmpeg"))
    if not ffmpeg:
        pytest.skip("No ffmpeg")
    sample = _sample()
    render(tmp_path, 16.75, *sample)
    assert (tmp_path / "preview.png").stat().st_size > 1000
    result = subprocess.run(
        [
            ffmpeg,
            "-v",
            "error",
            "-i",
            str(tmp_path / "wake.mp4"),
            "-vf",
            "scale=160:90",
            "-pix_fmt",
            "rgb24",
            "-f",
            "rawvideo",
            "-",
        ],
        check=True,
        capture_output=True,
    )
    frames = np.frombuffer(result.stdout, dtype=np.uint8).reshape(-1, 90, 160, 3)
    assert len(frames) == len(sample[3])
    assert (
        np.mean(np.abs(frames[0, 20:60, 75:].astype(float) - frames[-1, 20:60, 75:]))
        > 5
    )

    for a in SUPPORTED_ANGLES:
        sub = tmp_path / f"a{a:g}"
        sub.mkdir()
        shutil.copyfile(tmp_path / "wake.mp4", sub / "wake.mp4")
    comparison_movie(tmp_path)
    _check_panels(ffmpeg, tmp_path / "comparison.mp4", len(sample[3]), rows=5, cols=1)
    comparison_movie(tmp_path, STALL_ANGLES)
    _check_panels(ffmpeg, tmp_path / "comparison.mp4", len(sample[3]), rows=3, cols=3)
    comparison_movie(tmp_path, QUARTER_ANGLES)
    _check_panels(
        ffmpeg, tmp_path / "comparison-lift.mp4", len(sample[3]), rows=3, cols=3
    )
    _check_panels(
        ffmpeg, tmp_path / "comparison-wake.mp4", len(sample[3]), rows=5, cols=1
    )
    comparison_movie(tmp_path, ONSET_ANGLES, model="lm")
    for i, rows in enumerate((3, 2, 2), 1):
        _check_panels(
            ffmpeg, tmp_path / f"comparison-{i}.mp4", len(sample[3]), rows=rows, cols=3
        )


def _check_panels(ffmpeg, film, count, rows, cols):
    # Remove the 82-pixel header and decode each 840 x 296 tile at 1/8 size.
    decoded = subprocess.check_output(
        [
            ffmpeg,
            "-v",
            "error",
            "-i",
            str(film),
            "-vf",
            "crop=iw:ih-82:0:82,scale=iw/8:ih/8",
            "-pix_fmt",
            "rgb24",
            "-f",
            "rawvideo",
            "-",
        ]
    )
    tiles = np.frombuffer(decoded, dtype=np.uint8).reshape(
        count, rows, 37, cols, 105, 3
    )
    changes = np.abs(tiles[0].astype(float) - tiles[-1])
    assert np.all(changes[:, :, :, 52:].mean(axis=(1, 3, 4)) > 5)
