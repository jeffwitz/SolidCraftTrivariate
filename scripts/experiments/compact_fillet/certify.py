"""Exact homogeneous Jacobian polynomial and sign on complete tensor Bezier cells."""

from fractions import Fraction
from itertools import permutations, product
from math import comb
import numpy as np
from sympy.polys.rings import ring
from sympy import ZZ

R, U, V, W = ring("u,v,w", ZZ)


def transform(array, mat, axis):
    return np.moveaxis(
        np.tensordot(mat, np.moveaxis(array, axis, 0), axes=([1], [0])), 0, axis
    )


def jacobian_net(h):
    degrees = np.array(h.shape[:3]) - 1
    for axis, n in enumerate(degrees):
        m = np.array(
            [
                [
                    (-1) ** (j - i) * comb(j, i) * comb(n, j) if i <= j else 0
                    for i in range(n + 1)
                ]
                for j in range(n + 1)
            ],
            dtype=object,
        )
        h = transform(h, m, axis)
    polynomials = [
        R.from_dict({idx: int(c) for idx, c in np.ndenumerate(h[..., k]) if c})
        for k in range(4)
    ]
    cols = [[h.diff(var) for h in polynomials] for var in (U, V, W)] + [polynomials]
    det = R.zero
    for axes in permutations(range(4)):
        unsigned = (
            cols[0][axes[0]] * cols[1][axes[1]] * cols[2][axes[2]] * cols[3][axes[3]]
        )
        det += (-1) ** sum(
            a > b for i, a in enumerate(axes) for b in axes[i + 1 :]
        ) * unsigned
    if not det:
        raise ValueError("identically singular cell")
    degree = [max(i[k] for i in det) for k in range(3)]
    result = np.zeros(tuple(n + 1 for n in degree), dtype=object)
    for idx, c in det.items():
        result[idx] = int(c)
    for k, n in enumerate(degree):
        m = np.array(
            [
                [
                    Fraction(comb(i, j), comb(n, j)) if j <= i else 0
                    for j in range(n + 1)
                ]
                for i in range(n + 1)
            ],
            dtype=object,
        )
        result = transform(result, m, k)
    return result


def halves(net, axis):
    row = np.moveaxis(net, axis, 0)
    left, right = [], []
    while len(row):
        left.append(row[0])
        right.append(row[-1])
        row = (row[1:] + row[:-1]) * Fraction(1, 2)
    return [np.moveaxis(np.array(v), 0, axis) for v in (left, right[::-1])]


def strata(net, allowed):
    # Status on open subentities follows from positivity of Bernstein basis there.
    if min(net.flat) < 0:
        return False
    for axis_status in product((0, 1, None), repeat=3):
        part = net[
            tuple(
                slice(None) if a is None else (0 if a == 0 else -1) for a in axis_status
            )
        ]
        vanishes = np.all(np.asarray(part) == 0)
        expected = any(all(axis_status[a] == v for a, v in rail) for rail in allowed)
        if vanishes != expected:
            return False
    for rail in allowed:
        for axis, side in rail:
            selection = [slice(None)] * 3
            for a, s in rail:
                selection[a] = 0 if s == 0 else -1
            selection[axis] = 1 if side == 0 else -2
            if min(np.atleast_1d(net[tuple(selection)])) <= 0:
                return False
    return True


def certify(net, allowed, depth=0):
    if strata(net, allowed):
        return depth
    if depth >= 6:
        raise ValueError(
            f"inconclusive after {depth} dyadic splits: rails={allowed}, min={min(net.flat)}"
        )
    axis = depth % 3
    return max(
        certify(
            child,
            [rail for rail in allowed if all(a != axis or side == s for a, s in rail)],
            depth + 1,
        )
        for side, child in enumerate(halves(net, axis))
    )


def detect_rails(net):
    rails = []
    for free in range(3):
        axes = [i for i in range(3) if i != free]
        for x, y in product((0, 1), repeat=2):
            sl = [slice(None)] * 3
            for a, s in zip(axes, (x, y)):
                sl[a] = 0 if s == 0 else -1
            if np.all(net[tuple(sl)] == 0):
                rails.append(tuple(zip(axes, (x, y))))
    return rails
