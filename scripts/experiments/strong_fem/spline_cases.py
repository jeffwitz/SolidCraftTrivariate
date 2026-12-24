"""Frozen SolidCraft histories. Millimetres in the XY sketch plane."""

from copy import deepcopy
import numpy as np

PROFILES = {
    "circle": ("sketch.circle.center", dict(center=[24, 16], radius=5)),
    "ellipse": (
        "sketch.ellipse",
        dict(center=[24, 16], major=[30, 16], minor_radius=4),
    ),
    "convex": (
        "sketch.spline.control_point",
        dict(
            degree=3,
            periodic=True,
            points=[
                [30, 16],
                [28, 20],
                [24, 22],
                [20, 20],
                [18, 16],
                [20, 12],
                [24, 10],
                [28, 12],
            ],
        ),
    ),
    "concave": (
        "sketch.spline.control_point",
        dict(
            degree=3,
            periodic=True,
            points=[
                [26, 16],
                [29, 21],
                [24, 22],
                [19, 20],
                [17, 15],
                [20, 12],
                [24, 10],
                [28, 12],
            ],
        ),
    ),
}
CASES = [f"rim-{shape}-{mode}" for shape in PROFILES for mode in ("inside", "cross")]


def commands(k):
    if k not in CASES:
        raise ValueError(k)
    _, shape, mode = k.split("-")
    x = 14 if mode == "inside" else 24
    return [
        dict(command=c, params=deepcopy(p))
        for c, p in [
            (
                "solid.box",
                dict(corner=[0, 0, 0], length=48, width=32, height=8, operation="new"),
            ),
            (
                "solid.box",
                dict(
                    corner=[x, 6, 8],
                    length=34 - x,
                    width=20,
                    height=8,
                    operation="join",
                ),
            ),
            ("sketch.create", dict(plane="XY", name="Contour")),
            PROFILES[shape],
            ("sketch.finish", {}),
            ("solid.extrude", dict(distance=16, operation="cut")),
        ]
    ]


GROUPS = {"below": slice(0, 6), "above": slice(6, 12), "shoulder": slice(12, 18)}


def probes(k):
    x = commands(k)[1]["params"]["corner"][0]
    return np.array(
        [
            [u, v, z]
            for z in (6.63, 9.37)
            for u, v in [
                (30.87, 14.23),
                (30.61, 18.19),
                (28.13, 22.17),
                (28.21, 9.83),
                (25.23, 23.41),
                (25.23, 8.59),
            ]
        ]
        + [
            [x + dx, y, z]
            for y in (8.37, 23.63)
            for dx, z in [(-1.23, 6.63), (1.23, 6.63), (1.23, 9.37)]
        ]
    )
