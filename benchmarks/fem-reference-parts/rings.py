"""Exact test solids for the seam controls only. Never used as the CAD model.

A chart spans polar angle, then meridian station u and inward v. In
the band r = 30 - (5+5v) cos(theta), z = 105 - (5+5v) sin(theta),
t = tan(theta/2) is affine in u. Changing the t split changes where two
parent traces meet, without moving any point of the physical surface.
"""

from fractions import Fraction as Q
import argparse
import itertools
import json
import math
from pathlib import Path

from shoulder import launch

HALF = Q(1, 2)
ONE = (Q(0), Q(1))


def arc(a, b):
    # Polarisation of (1-t^2, 2t, 1+t^2) at the two interval ends.
    return [(1 - x * y, x + y, 1 + x * y) for x, y in [(a, a), (a, b), (b, b)]]


def rings():
    # Match the eight azimuths of the output being checked.
    for quadrant in range(4):
        for a, b in [(0, HALF), (HALF, 1)]:
            p = arc(a, b)
            for _ in range(quadrant):
                p = [(-y, x, w) for x, y, w in p]
            yield p


def meridian(a, b, d):
    return [(30 * w - d * c, 105 * w - d * s, w) for c, s, w in arc(a, b)]


def offset(a, b):
    return list(zip(meridian(a, b, 5), meridian(a, b, 10)))


def links(a, b):
    # Ruled transition from radius 10 to the two far lines of the square.
    # Polarise R(t), Z(t), W(t) multiplied by 1, and W(t) multiplied
    # by the affine endpoint coordinate, on the very same parameter.
    line = [(10, 105), (10, 85)] if a == 0 else [(10, 85), (30, 85)]
    profile = meridian(a, b, 10)
    result = []
    for k in range(4):
        # Four Bernstein coefficients of the prescribed cubic polynomials.
        samples = [
            (profile[k - j], line[j], Q(math.comb(2, k - j), math.comb(3, k)))
            for j in (0, 1)
            if 0 <= k - j <= 2
        ]
        near = [sum(q * p[i] for p, _, q in samples) for i in range(3)]
        far = [sum(q * p[2] * v[i] for p, v, q in samples) for i in range(2)]
        result.append((near, (*far, near[2])))
    return result


def sections(split):
    ts = (0, split, 1) if split else (0, 1)
    for a, b in zip(ts, ts[1:]):
        yield offset(a, b), (True, Q(a), Q(b))
    for a, b in [(0, HALF), (HALF, 1)]:
        yield links(a, b), (False, Q(a), Q(b))
    for left, r, b, t in [
        (10, 20, 105, 200),
        (20, 25, 105, 200),
        (30, 50, 85, 95),
        (30, 50, 95, 100),
        (10, 30, 0, 85),
        (30, 50, 0, 85),
    ]:
        yield [[(s, z, 1) for z in (b, t)] for s in (r, left)], None


def patch(name, az, rz):
    h = [
        (x * r, y * r, h * z, h * w) for x, y, h in az for row in rz for r, z, w in row
    ]
    scale = math.lcm(*(v.denominator for p in h for v in p))
    grid = [len(az), len(rz), 2]
    return dict(
        id=name,
        shape=grid,
        degrees=[n - 1 for n in grid],
        knots=[[[0, 1]] * n + [[1, 1]] * n for n in grid],
        controls=[[int(v * scale) for v in p] for p in h],
    )


def side(name, axis, high, interval=ONE):
    def pair(t):
        return [t.numerator, t.denominator]

    return dict(
        parent=name,
        axis=axis,
        upper=bool(high),
        domain=[[[0, 1], [1, 1]], list(map(pair, interval))],
    )


def share(f, g, flip=False):
    return dict(
        first=f,
        second=g,
        orientation=dict(swap=False, flip_first=False, flip_second=flip),
    )


def end(rz, i, j):
    r, z, w = rz[-i][-j]
    return Q(r, w), Q(z, w)


def pair_sides(parts, interfaces, boundary):
    pending = {}
    radial = [[], []]
    for name, (rz, curved) in parts.items():
        for axis, hi in itertools.product((1, 2), (0, 1)):
            if curved and axis == 2 and hi == curved[0]:
                radial[hi].append((name, *curved[1:]))
                continue
            ends = [end(rz, hi, i) if axis == 1 else end(rz, i, hi) for i in (0, 1)]
            key = tuple(sorted(ends))
            f = side(name, axis, hi)
            if key in pending:
                g, start = pending.pop(key)
                interfaces.append(share(f, g, start != ends[0]))
            else:
                pending[key] = (f, ends[0])
    for (x, a, b), (y, c, d) in itertools.product(*radial):
        seg = (max(a, c), min(b, d))
        if seg[0] < seg[1]:
            interfaces.append(
                share(
                    side(x, 2, 0, [(q - a) / (b - a) for q in seg]),
                    side(y, 2, 1, [(q - c) / (d - c) for q in seg]),
                )
            )
    for ends, (f, _) in pending.items():
        z = {p[1] for p in ends}
        role = "cap_start" if z == {0} else "cap_end" if z == {200} else "lateral"
        label = f"test-{len(boundary)}"
        boundary.append(
            dict(
                feature=label,
                region=f,
                metadata={},
                lineage=dict(
                    operation_id="meridian", role=role, sketch_entity_id=label
                ),
            )
        )


def build(split=None):
    parents, interfaces, boundary = [], [], []
    charts = list(sections(split))
    slices = list(rings())
    for i, angle in enumerate(slices):
        parts = {}
        for j, chart in enumerate(charts):
            name = f"sector_{i}_{j}"
            parts[name] = chart
            parents.append(patch(name, angle, chart[0]))
            adjacent = f"sector_{(i + 1) % len(slices)}_{j}"
            interfaces.append(share(side(name, 0, 1), side(adjacent, 0, 0)))
        pair_sides(parts, interfaces, boundary)
    return dict(
        schema="native_nurbs_body_v1",
        parents=parents,
        interfaces=interfaces,
        boundary_regions=boundary,
        embedded_edges=[],
    )


def variants():
    return {"contact": None, "original_station": Q(1, 3), "moved": HALF}


def test(binary, out, sizes):
    out.mkdir(exist_ok=True, parents=True)
    shift = math.degrees(2 * math.atan(float(HALF)))
    extra = [shift + i * h for h in (0.1, 0.01, 0.001) for i in (-1, 1)]
    for h in sizes:
        for name, position in variants().items():
            file = out / f"{name}.body.json"
            if not file.exists():
                file.write_text(json.dumps(build(position)))
            if json.loads(file.read_text()) != json.loads(json.dumps(build(position))):
                raise ValueError(f"{name} control has changed")
            opts = dict(resolve="native_uniform", spacing=h)
            launch(binary, file, opts, 8, out / f"{name}-{h}.json", extra)


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("binary", type=Path)
    opt.add_argument("out", type=Path)
    opt.add_argument("sizes", type=float, nargs="+")
    args = opt.parse_args()
    test(args.binary.resolve(), args.out, args.sizes)
