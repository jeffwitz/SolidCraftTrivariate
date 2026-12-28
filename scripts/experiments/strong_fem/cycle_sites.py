"""Spatial sampling independent of the analysis grids, in millimetres."""

import numpy as np
from parts import part

# Physical design segments in native interface order 3, 16, 13, 4.
SEGMENTS = [
    ((400 / 3, 0), (126, 30)),
    ((126, 62), (134.5, 71)),
    ((88, 62), (75, 71)),
    ((200 / 3, 0), (88, 30)),
]


def probes(k):
    if k in ("M4", "M5", "M6", "M7", "M8"):
        from independent_layout import segments

        d = part(k)
        lines = segments(k)
    else:
        d = part("M")
        lines = SEGMENTS
    out = []

    def append(pair, offsets):
        a, b = np.array(pair, dtype=float)
        x, y = b - a
        normal = np.array([-y, x]) / np.hypot(x, y)
        for t in (0.217, 0.463, 0.781):
            for delta in offsets:
                xy = a + t * (b - a) + delta * normal
                for z in (0.173, 0.827):
                    out.append([*xy, z * d["H"]])

    for pair in lines:
        append(pair, (-1.13, 1.13))
    for loop in d["loops"][1:]:
        edges = list(zip(loop, loop[1:] + loop[:1]))
        area = sum(x * v - y * u for (x, y), (u, v) in edges)
        for pair in edges:
            append(pair, [-2.13 * np.sign(area)])
    if k in ("M7", "M8"):
        import json
        from pathlib import Path

        out.extend(json.loads(Path(k + ".active.json").read_text()))
    points = np.array(out)
    if k == "M3":
        points[:, 1] /= 2
    return points
