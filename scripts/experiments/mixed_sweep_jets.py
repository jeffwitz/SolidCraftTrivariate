"""Sample both sides of each interior join from mixed_sweep --jets and its CSV.

This diagnostic differentiates the final, weighted functions in physical
space. The symbolic polynomial identities in Rust remain the actual proof.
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
    operators = [np.zeros((len(p), n)) for _, _, p in nets]
    joins = []
    for line in stream:
        action, i, j, k, *tail = line.split()
        i, j, k = map(int, (i, j, k))
        if action == "E":
            operators[i][j, k] = float(Fraction(tail[0]))
        elif action == "J" and len(tail) == (4 if k == 0 else 0):
            joins.append((i, j, k, [float(Fraction(t)) for t in tail]))
        else:
            raise ValueError("Bad trace diagnostic")
    if len(joins) != count:
        raise ValueError("Truncated trace diagnostic")

    def vector(key):
        return np.array(
            [int(t["numerator"]) / int(t["denominator"]) for t in frame[key]]
        )

    return (
        operators,
        joins,
        vector("origin"),
        np.stack([vector("y_axis"), vector("normal")]),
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
            return frame @ (basis([side, h, d]) @ p - origin)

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
    return b @ p, b @ op, np.linalg.solve(jac, db @ op)


def check(source, stream):
    nets = list(cells(source))
    op, joins, origin, frame = read_extraction(stream, nets)
    worst = np.zeros(3)
    scale = np.ptp(np.concatenate([p[:, :3] for _, _, p in nets]), axis=0).max()
    samples = list(product((0.266, 0.687), (0.356, 0.809)))
    for i, j, axis, w in joins:
        for u, v in samples:
            a, b, g = trace(nets[i], op[i], axis, 1, w, u, v, origin, frame)
            x, y, h = trace(nets[j], op[j], axis, 0, w, u, v, origin, frame)
            differences = [
                np.max(np.abs(a - x)) / scale,
                np.max(np.abs(b - y)),
                np.max(np.abs(g - h))
                / max(1 / scale, np.max(np.abs(g)), np.max(np.abs(h))),
            ]
            if not np.all(np.asarray(differences) < 1e-8):
                raise ValueError(f"Trace mismatch on cells {i}, {j}: {differences}")
            worst = np.maximum(worst, differences)
    print(f"{len(joins)} joins, {len(samples)} samples per join")
    print("Maximum normalized position, value and physical gradient differences", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source", type=Path, help="CSV corresponding to the diagnostic on stdin"
    )
    check(parser.parse_args().source, sys.stdin)
