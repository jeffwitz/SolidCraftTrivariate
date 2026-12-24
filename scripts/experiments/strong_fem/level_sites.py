"""Shared physical locations selected from the two operations only."""

from level_body import dims
import numpy as np


def probes(k):
    d = dims(k)
    locations = []
    for into, dz in [(1, -1.37), (1, 1.37), (-1, -1.37)]:
        for i in range(2):
            lo, hi = d["foot"][1 - i]
            for j, edge in enumerate(d["foot"][i]):
                sign = (1 - 2 * j) * (1 if d["load_z"] > d["H"] else -1)
                for t in (0.217, 0.463, 0.781):
                    point = [edge + into * sign * 2.13, lo + t * (hi - lo)]
                    locations.append([*point[:: 1 - 2 * i], d["H"] + dz])
    return np.array(locations)


def classify(shape, d, rim):
    center = [(a + b) / 2 for a, b in d["foot"]]
    load = [*center, d["load_z"]]
    for face in shape.faces:
        p = np.array(list(face.center))
        if abs(p[0]) < 1e-7:
            face.name = "clamp"
        elif np.linalg.norm(p - load) < 1e-7 and abs(face.mass - d["area"]) < 1e-7:
            face.name = "end"
        else:
            face.name = "free"
    count = 0
    for edge in set(shape.edges):
        p = edge.center
        if abs(p[2] - d["H"]) < 1e-7 and any(
            abs(p[i] - t) < 1e-7 for i in range(2) for t in d["foot"][i]
        ):
            edge.maxh = rim
            count += 1
    assert count == 4, count
