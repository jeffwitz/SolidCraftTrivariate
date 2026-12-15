"""Exact local alternate atlas for two monotone polynomial cubic walls."""

import json
from pathlib import Path
import sympy as sp
import numpy as np
from compact_pocket.certificate import certify_span

t, r = sp.symbols("t r")


def walls(body):
    """Use cyclic world frames to preserve the orientation of the output."""
    for axis in range(3):
        frame = tuple((axis + i) % 3 for i in range(3))
        yield from sides(body, frame)


def sides(body, frame):
    """Extract cubic extrusion sides in the sweep frame, grouped by tip."""
    from collections import defaultdict

    groups = defaultdict(list)
    for p in body["parents"]:
        n, m, k = p["shape"]
        if n != 4 or p["degrees"][0] != 3:
            continue
        for j in (0, m - 1):
            net = sp.Matrix(p["controls"])[:, list(frame) + [3]]
            if any(w <= 0 for w in net[:, 3]):
                raise ValueError("nonpositive control weight")
            lines = [[net[(i * m + j) * k + h, :] for i in range(n)] for h in range(k)]
            if any(len(set(row[3] for row in line)) != 1 for line in lines):
                continue
            xy = [
                [tuple(v[a] / v[3] for a in range(2)) for v in line] for line in lines
            ]
            if any(line != xy[0] for line in xy):
                continue
            heights = [{v[2] / v[3] for v in line} for line in lines]
            if any(len(h) != 1 for h in heights):
                continue
            hs = [next(iter(h)) for h in heights]
            if hs != sorted(hs) or hs[-1] <= hs[0]:
                continue
            for line in (xy[0], xy[0][::-1]):
                if all(a[0] < b[0] for a, b in zip(line, line[1:])):
                    groups[(*line[-1], hs[0], hs[-1], line[0][0])].append(
                        (p["id"], line)
                    )
    for (_, _, lo, hi, _), group in groups.items():
        for name, a in group:
            for other, b in group:
                if (
                    name != other
                    and all(x[1] < y[1] for x, y in zip(a, a[1:]))
                    and all(x[1] > y[1] for x, y in zip(b, b[1:]))
                ):
                    yield (name, other), a, b, lo, hi, frame


def curve(line):
    # Cubic Bernstein coefficients are supplied by the native wall.
    return sum(
        (
            sp.Matrix(v) * sp.binomial(3, i) * t**i * (1 - t) ** (3 - i)
            for i, v in enumerate(line)
        ),
        sp.zeros(2, 1),
    ).expand()


def control_net(xy, lo, hi):
    """Cubic Hermite endpoint data give the four Bernstein controls."""
    net = np.empty((4, 2, 2, 4), dtype=object)
    for side in range(2):
        v = xy.subs(r, side)
        a, b = v.subs(t, 0), v.subs(t, 1)
        tangent = v.diff(t) / 3
        for i, pt in enumerate([a, a + tangent.subs(t, 0), b - tangent.subs(t, 1), b]):
            for k, height in enumerate((lo, hi)):
                net[i, side, k] = [*pt, sp.sympify(height), sp.Integer(1)]
    return net


def partition(lower, upper, lo, hi):
    if hi <= lo or lower[-1] != upper[-1] or lower[0][0] != upper[0][0]:
        raise ValueError("unmatched opening")
    for line, sign in ((lower, 1), (upper, -1)):
        if len(line) != 4 or not all(
            a[0] < b[0] and sign * (b[1] - a[1]) > 0 for a, b in zip(line, line[1:])
        ):
            raise ValueError("expected monotone sides")
    x0 = lower[0][0]
    tip, y = lower[-1]
    h = (upper[0][1] - lower[0][1]) / sp.Integer(2)
    right = tip + h
    area = 0
    patches = []
    for line, sign in ((lower, 1), (upper, -1)):
        c = curve(line)
        height = line[0][1] - sign * h
        area += sign * sp.integrate(
            (c[1] - height) * c[0].diff(t), (t, 0, 1)
        ) + h * abs(y - height)
        outer = [
            sp.Matrix([x0, height]),
            sp.Matrix([right, height]),
            sp.Matrix([right, y]),
        ]
        for j in range(2):
            wall = c.subs(t, (t + j) / 2)
            edge = (1 - t) * outer[j] + t * outer[j + 1]
            xy = ((1 - r) * wall + r * edge).expand()
            if sign > 0:
                xy = xy.subs(t, 1 - t)
            jac = xy.jacobian([t, r])
            det = jac.det().expand()
            net = control_net(xy, lo, hi)
            proof = certify_span("local", 3, 1, net, False)
            lower_bound = sp.Rational(proof["min_positive_bernstein"])
            dt = np.diff(net[:, :, 0, :2], axis=0) * 3
            dr = np.diff(net[:, :, 0, :2], axis=1)

            def squared_bound(v):
                return max(sum(row**2) for row in v.reshape(-1, 2))

            quality = lower_bound / sp.sqrt(squared_bound(dt) * squared_bound(dr))
            patches.append((xy, quality, sp.integrate(det, (t, 0, 1), (r, 0, 1))))
    if sum(p[2] for p in patches) != area:
        raise ValueError("inconsistent local area")
    return patches, area * (hi - lo)


if __name__ == "__main__":
    import sys

    body = json.loads(Path(sys.argv[1]).read_bytes())["body"]
    for names, a, b, lo, hi, frame in walls(body):
        try:
            pieces, vol = partition(a, b, lo, hi)
            print(names, lo, hi, vol.evalf(), [float(p[1]) for p in pieces])
        except ValueError as exc:
            print(names, exc)
