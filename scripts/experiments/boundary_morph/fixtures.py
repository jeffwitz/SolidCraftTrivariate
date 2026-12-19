"""Illustrative sections; the construction uses no named-part dimensions."""

import numpy as np
from pathlib import Path
from scipy.interpolate import BPoly


def wall():
    raw = np.loadtxt(
        Path(__file__).resolve().parents[3] / "tests/references/concentric_section.txt"
    ).reshape(-1, 4, 3)
    b = BPoly(raw.transpose(1, 0, 2), np.arange(len(raw) + 1))
    h = b(np.linspace(0, len(raw), len(raw) * 128 + 1))
    xy = h[:, :2] / h[:, 2:]
    # Sample the original splines by approximate arclength, not a resampled offset.
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    t = np.interp(
        np.linspace(0, length[-1], 480, endpoint=False),
        length,
        np.linspace(0, len(raw), len(length)),
    )
    q = b(t)
    return q[:, :2] / q[:, 2:]


def exterior():
    # XZ section at Y=-20. Two R2 rounds; preserve the two lower corners.
    t = np.linspace(0, np.pi / 2, 25)
    return np.vstack(
        (
            [[-35.5, 0], [45, 0]],
            np.c_[43 + 2 * np.cos(t), 48 + 2 * np.sin(t)],
            np.c_[-33.5 - 2 * np.sin(t), 48 + 2 * np.cos(t)],
        )
    )


def oval(cx, cy, a, b, n=96):
    u = np.arange(n) * 2 * np.pi / n
    return np.c_[cx + a * np.cos(u), cy + b * np.sin(u)]


def plate():
    t = np.arange(360) * np.pi / 180
    rad = 1 + 0.14 * np.cos(3 * t + 0.4) + 0.04 * np.sin(5 * t)
    outer = np.c_[37 * rad * np.cos(t), 24 * rad * np.sin(t)]
    return [outer, oval(-17, 5, 7, 5), oval(2, -7, 9, 4), oval(20, 4, 4, 6)]


def native_rims():
    from radial import RationalRim

    raw = np.loadtxt(
        Path(__file__).resolve().parents[3] / "tests/references/concentric_section.txt"
    ).reshape(-1, 4, 3)
    # Extracted X,Z controls, including homogeneous weights of the R2 rounds.
    upper = [
        [[135, 144, 3], [135, 148, 3], [176, 200, 4], [258, 300, 6]],
        [[-201, 300, 6], [-138, 200, 4], [-106.5, 148, 3], [-106.5, 144, 3]],
    ]
    outside = [
        [[-35.5, 0, 1], [45, 0, 1]],
        [[45, 0, 1], [45, 48, 1]],
        upper[0],
        [[43, 50, 1], [-33.5, 50, 1]],
        upper[1],
        [[-35.5, 48, 1], [-35.5, 0, 1]],
    ]
    return RationalRim(raw), RationalRim(outside)
