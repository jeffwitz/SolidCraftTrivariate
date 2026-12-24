"""Paired physical probes and independent STEP face selection."""

from math import acos, sin, cos, pi
import numpy as np
from cross_geometry import parse, commands

GROUPS = {
    "arc_below": slice(0, 6),
    "arc_above": slice(6, 12),
    "crossing": slice(12, 18),
    "free_arc": slice(18, 24),
    "straight": slice(24, 32),
}


def probes(k):
    d = parse(commands(k))
    x, y, r, z = d["x"], d["y"], d["r"], d["H"]
    a, b = d["foot"][0]
    theta = acos(d["delta"] / r)
    out = []

    def arc(start, span, height):
        for sign in (-1, 1):
            for f in (0.217, 0.463, 0.781):
                angle = sign * (start + span * f)
                out.append(
                    [x + (r + 1.47) * cos(angle), y + (r + 1.47) * sin(angle), height]
                )

    arc(0, theta, z - 1.37)
    arc(0, theta, z + 1.37)
    for sign in (-1, 1):
        for dx, dz in [(-1.23, -1.37), (1.23, -1.37), (1.23, 1.37)]:
            out.append([a + dx, y + sign * (d["s"] + 1.63), z + dz])
    arc(pi - theta, theta, z - 1.37)
    for sign in (-1, 1):
        for dy in (2.31, 5.17):
            for dz in (-1.37, 1.37):
                out.append([b - 2.13, y + sign * dy, z + dz])
    for u, v, w in out:
        assert (u - x) ** 2 + (v - y) ** 2 > r * r
        if w > z:
            assert a < u < b and abs(v - y) < d["g"]
    return np.array(out)


def classify(shape, d, rim):
    top = [*d["centroid"], d["load_z"]]
    for face in shape.faces:
        p = np.array(list(face.center))
        if abs(p[0]) < 1e-7:
            face.name = "clamp"
        elif np.linalg.norm(p - top) < 1e-7 and abs(face.mass - d["area"]) < 1e-7:
            face.name = "end"
        else:
            face.name = "free"
    for edge in set(shape.edges):
        p = edge.center
        if abs(p[2] - d["H"]) < 1e-7 or (
            "frame" not in d
            and abs(p[0] - d["x"]) <= d["r"] + 1e-7
            and abs(p[1] - d["y"]) <= d["r"] + 1e-7
        ):
            edge.maxh = rim
