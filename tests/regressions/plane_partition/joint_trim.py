"""Independent finite-line intersection checks for a fitted circular edge."""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import acos, pi, sqrt
from pathlib import Path
import random
import shlex

from cut_tangent import HERE, POSES, replay
from drawing import features, transform
from replay import read
from webwalls import difference, dot


def verify_roots(data, move):
    # No reconstructed support or fitted radius participates. Both
    # endpoint circles of the authored arc, and every intervening radius,
    # must cross the actual sketch segment inside the reported interval.
    words = shlex.split(move)
    sk, _, tool, _ = features(data)

    def geometry(profile, name, keys):
        sketch = profile["sketch"]
        (curve,) = (c for c in sketch["curves"] if c["id"] == name.rsplit("/", 1)[1])
        return [
            tuple(F(str(v)) for v in sketch["points"][curve[k]]["pos"]) for k in keys
        ]

    a, b = geometry(tool, words[1], "ab")
    p, q, center = geometry(sk, words[2], "abc")
    assert a + b == tuple(map(F, words[4:8]))
    lo, hi = map(F, words[9:11])
    assert 0 < lo < hi < 1

    def norm2(v):
        return dot(v, v)

    d = difference(b, a)
    v = difference(a, center)
    along = dot(v, d)
    rate = norm2(d)
    assert (along + lo * rate) * (along + hi * rate) > 0
    target = tuple(map(F, words[12:14]))
    pos = difference(a, target)
    limit = F(words[words.index("bound_mm2") + 1])
    for t in (lo, hi):
        assert norm2(pos) + 2 * t * dot(pos, d) + t**2 * rate <= limit

    radii = [norm2(difference(pt, center)) for pt in (p, q)]
    assert radii[0] != radii[1]
    for r2 in radii:

        def poly(t):
            return norm2(v) - r2 + t * (2 * along + rate * t)

        assert poly(lo) * poly(hi) <= 0

    # Check that both rays are inside the requested counterclockwise
    # quadrant, not the other intersection on the full circle.
    def cross(x, y):
        return x[0] * y[1] - x[1] * y[0]

    for t in (lo, hi):
        ray = [x + t * z for x, z in zip(v, d, strict=True)]
        assert cross(difference(p, center), ray) > 0
        assert cross(ray, difference(q, center)) > 0


def section_volume(a, depth, height):
    # Remove a rectangle and half of a circular segment from the upper side.
    offset = 4 - a
    cap = (16 * acos(offset / 4) - offset * sqrt(16 - offset**2)) / 2
    return height * (74 * 46 - (4 - pi) * 16 - a * depth - cap)


def notch(width, depth, height, right=False):
    data = read(HERE / "cut_fitted_arc.json")
    _, plate, tool, cut = features(data)
    for op in (plate, cut):
        op["extent"]["distance"] = str(height)
    x, y = (74 - width, 76) if right else (-2, width)
    rect = [(x, 42 - depth), (y, 42 - depth), (y, 49), (x, 49)]
    for p, (u, v) in zip(tool["sketch"]["points"][1:], rect, strict=True):
        p["pos"] = transform_point(u, v)
    return data


def transform_point(u, v):
    from math import cos, radians, sin

    theta = radians(17)
    c, s = cos(theta), sin(theta)
    return [round(12 + u * c - v * s, 6), round(-7 + u * s + v * c, 6)]


def generated(seed):
    rng = random.Random(seed)
    for _ in range(50):
        width = rng.uniform(1, 2.1)
        depth = rng.randrange(7, 15)
        height = rng.randrange(6, 15)
        yield (
            notch(width, depth, height, bool(rng.randrange(2))),
            section_volume(width, depth, height),
        )


def main(exe, extra):
    for name in ("cut_fitted_arc.json", "cut_fitted_right.json"):
        data = read(HERE / name)
        assert [x["pos"] for x in features(data)[2]["sketch"]["points"]] == [
            x["pos"]
            for x in features(notch(1, 9, 9, "right" in name))[2]["sketch"]["points"]
        ]
        for pose in POSES:
            scale = pose[-1] if len(pose) == 4 else 1
            replay(
                exe,
                transform(data, *pose),
                section_volume(1, 9, 9) * scale**3,
                True,
                True,
                verify_roots,
            )
        print(name, "both endpoint circles covered", flush=True)
    # Almost tangent to the guiding circle, or reaching the end
    # of the short retained interval. Neither leaves a budget for
    # the full intersection uncertainty on the finite segment.
    for right in (False, True):
        for width in (0.000002, 0.001, 3.99):
            for pose in POSES:
                bad = transform(notch(width, 9, 9, right), *pose)
                replay(exe, bad, None, False)
    print("Insufficient joint budgets refused in three frames", flush=True)
    if extra:
        for i, (data, volume) in enumerate(generated(20261231)):
            for pose in POSES:
                scale = pose[-1] if len(pose) == 4 else 1
                replay(
                    exe,
                    transform(data, *pose),
                    volume * scale**3,
                    True,
                    True,
                    verify_roots,
                )
            print(i + 1, "in three frames", flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("--generated", action="store_true")
    args = p.parse_args()
    main(args.exe.resolve(), args.generated)
