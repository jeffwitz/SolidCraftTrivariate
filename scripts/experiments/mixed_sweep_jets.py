"""Sample both sides of each interior join from mixed_sweep --jets and its CSV.

This diagnostic differentiates the factored basis through order two in the
orthonormal sweep frame. The exact identities in Rust provide the proof.
"""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from mixed_sweep_vtu import bernstein, cells


def read_extraction(stream, nets):
    frame = json.loads(next(stream))
    n, size, count = map(int, next(stream).split())
    if size != len(nets) or min(n, size, count) < 1:
        raise ValueError("Unexpected atlas size")
    spans, bounds, active, joins = [], [], [], []
    for line in stream:
        action, *values = line.split()
        if action == "S" and len(values) == 18:
            v = [float(Fraction(t)) for t in values]
            spans.append((*v[:2], np.array(v[2:]).reshape(4, 4)))
        elif action == "B" and len(values) == 4:
            bounds.append([float(Fraction(t)) for t in values])
        elif action == "C" and len(values) == 5:
            active.append(list(map(int, values)))
        elif action == "J":
            i, j, k = map(int, values[:3])
            joins.append((i, j, k, [float(Fraction(t)) for t in values[3:]]))
        else:
            raise ValueError("Bad trace diagnostic")
    if len(joins) != count or len(bounds) * 4 != n or len(active) != size:
        raise ValueError("Truncated trace diagnostic")
    operators = [
        (spans[s], np.array(g), np.array([bounds[j] for j in g]), n) for s, *g in active
    ]

    def vector(key):
        return np.array(
            [int(t["numerator"]) / int(t["denominator"]) for t in frame[key]]
        )

    return (
        operators,
        joins,
        vector("origin"),
        np.stack([vector("x_axis"), vector("y_axis"), vector("normal")]),
    )


def shape(kind, weights, xyz):
    s, h, d = xyz
    if kind == "right":
        s, h = 1 - s, 1 - h
    if kind in ("left", "right"):
        # A sweep coordinate and fractional height map to the simplex.
        s, h = s * (1 - h), s * h
    w = bernstein(kind, *np.asarray([s, h, d])[:, None])[0] * weights
    return w / w.sum()


def trace(cell, op, axis, side, window, u, v, origin, frame):
    _, kind, net = cell
    p = net[:, :3]

    def basis(x):
        return shape(kind, net[:, 3], x)

    if axis == 0:
        # At a station invert the unrounded window. The height is unchanged
        # at both layer ends and the depth is unchanged at its bottom.
        def corner(h, d):
            return frame[1:] @ (basis([side, h, d]) @ p - origin)

        lo = corner(0, 0)
        hi = np.array([corner(1, 0)[0], corner(0, 1)[1]])
        target = np.reshape(window, (2, 2))
        t = target[:, 0] + (target[:, 1] - target[:, 0]) * [u, v]
        x = np.r_[side, (t - lo) / (hi - lo)]
    else:
        x = np.insert([u, v], axis, side)
    if not np.all((0 <= x) & (x <= 1)):
        raise ValueError("Sample outside the declared incidence")
    b = basis(x)
    db = np.stack([basis(x + 1e-20j * e).imag / 1e-20 for e in np.eye(3)])
    jac = db @ p
    if not np.linalg.det(jac) > 0:
        raise ValueError("Nonpositive interface determinant at sample")
    point = b @ p
    return point, *physical_jets(op, frame @ (point - origin))


def physical_jets(op, xyz):
    # Differentiate the independent low-degree factors, in mm. There is
    # no finite difference across the joint, even on very short strips.
    (a, b, rows), groups, bounds, n = op
    x, h, d = xyz
    u = (x - a) / (b - a)
    v = 1 - u
    sx = np.array([v**3, 3 * u * v**2, 3 * u * u * v, u**3]) @ rows
    dx = 3 * np.array([v * v, 2 * u * v, u * u]) @ np.diff(rows, axis=0) / (b - a)
    ddx = 6 * np.array([v, u]) @ np.diff(rows, n=2, axis=0) / (b - a) ** 2

    def linear(t, lo, hi):
        w = hi - lo
        return (
            np.stack([hi - t, t - lo], axis=1) / w[:, None],
            np.array([-1.0, 1.0]) / w[:, None],
        )

    sh, dh = linear(h, *bounds[:, :2].T)
    sd, dd = linear(d, *bounds[:, 2:].T)

    def assemble(p, q, r):
        out = np.zeros(n)
        local = p[:, None, None] * q[:, :, None] * r[:, None, :]
        out.reshape(-1, 4)[groups] = local.reshape(-1, 4)
        return out

    # Both pure transverse second derivatives vanish identically.
    y = assemble(sx, sh, sd)
    g = np.stack([assemble(dx, sh, sd), assemble(sx, dh, sd), assemble(sx, sh, dd)])
    m = np.stack(
        [
            assemble(ddx, sh, sd),
            assemble(dx, dh, sd),
            assemble(dx, sh, dd),
            assemble(sx, dh, dd),
        ]
    )
    if not (np.isclose(y.sum(), 1) and y.min() >= -1e-10):
        raise ValueError("Basis is not a nonnegative partition")
    return y, g, m


def check(source, stream):
    nets = list(cells(source))
    op, joins, origin, frame = read_extraction(stream, nets)
    worst = np.zeros(4)
    scale = np.ptp(np.concatenate([p[:, :3] for _, _, p in nets]), axis=0).max()
    samples = list(product((0.266, 0.687), (0.356, 0.809)))
    for i, j, axis, w in joins:
        for u, v in samples:
            a = trace(nets[i], op[i], axis, 1, w, u, v, origin, frame)
            b = trace(nets[j], op[j], axis, 0, w, u, v, origin, frame)
            differences = [np.max(np.abs(a[0] - b[0])) / scale]
            for k, (s, t) in enumerate(zip(a[1:], b[1:])):
                differences.append(
                    np.abs(s - t).max()
                    / max(scale ** (-k), np.abs(s).max(), np.abs(t).max())
                )
            if not np.all(np.asarray(differences) < 1e-8):
                raise ValueError(f"Trace mismatch on cells {i}, {j}: {differences}")
            worst = np.maximum(worst, differences)
    print(f"{len(joins)} joins, {len(samples)} samples per join")
    print("Maximum normalized position, value, gradient and Hessian differences", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", type=Path, help="CSV corresponding to the diagnostic on stdin"
    )
    check(parser.parse_args().source, sys.stdin)
