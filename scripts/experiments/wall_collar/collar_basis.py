"""Scalar spline extraction on a certified annular section, in its own frame."""

from fractions import Fraction as F
from itertools import product
import numpy as np
from geometry import average, net, radial


def smooth(section, i, rim=False):
    # The first four radial poles control the entire collar. The box pole
    # can have an independent derivative without affecting the wall patch.
    a, b = section.strips[i - 1], section.strips[i]
    return all(
        average(a[-2][r], b[1][r]) == b[0][r] for r in ([4] if rim else range(4))
    )


def angular(i, j, r, k, joins):
    if j in (1, 2):
        return {(i, j, r, k): F(1)}
    s = (i + (j == 3)) % len(joins)
    if not joins[s][r == 4]:
        return {(s, 0, r, k): F(1)}
    return {((s - 1) % len(joins), 2, r, k): F(1, 2), (s, 1, r, k): F(1, 2)}


def rows(i, layer, joins):
    # Extract the radial unit vectors by the geometry's same simple knot.
    eye = tuple(tuple(F(a == b) for b in range(5)) for a in range(5))
    for j, w, k in product(range(4), radial(eye, layer), range(4)):
        yield {
            key: value * factor
            for r, value in enumerate(w)
            if value
            for key, factor in angular(i, j, r, k, joins).items()
        }


def extraction(section, depth):
    """Return fitted-ladder (nodes, [(global indices, extraction, net)])."""
    joins = tuple(
        (smooth(section, i), smooth(section, i, True))
        for i in range(len(section.spans))
    )
    indices = {}
    parts = []
    for i, layer in product(range(len(joins)), range(2)):
        local = {}
        entries = []
        for a, row in enumerate(rows(i, layer, joins)):
            for key, x in row.items():
                index = indices.setdefault(key, len(indices))
                entries.append((a, local.setdefault(index, len(local)), x))
        c = np.zeros((64, len(local)))
        for a, b, x in entries:
            c[a, b] = x
        h = np.array(net(section, i, layer, depth), float)
        parts.append((np.array(list(local)), c, h))
    nodes = np.array(
        [
            (*section.strips[i][j][r], depth[0] + F(k, 3) * (depth[1] - depth[0]), 1)
            for i, j, r, k in indices
        ],
        float,
    )
    return nodes, parts
