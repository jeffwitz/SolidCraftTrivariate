"""Use a visibility fan only for correspondence; fronts compete by distance."""

from fractions import Fraction as Q
import numpy as np
from scipy.interpolate import BPoly
from scipy.optimize import linprog
from medial import distances
from section import elevate
from section import edges


def guide(arcs):
    x = np.arange(32) / 32
    p = np.vstack([BPoly(np.array(c, float)[:, None, :], [0, 1])(x) for c in arcs])
    t = np.roll(p, -1, axis=0) - p
    normal = np.column_stack([t[:, 1], -t[:, 0]]) / np.linalg.norm(t, axis=1)[:, None]
    lp = linprog(
        [0, 0, -1],
        A_ub=np.column_stack([normal, np.ones(len(p))]),
        b_ub=(p * normal).sum(1),
        bounds=(None, None),
    )
    if not lp.success or lp.x[-1] <= 0:
        raise ValueError("no visibility centre")
    return p, lp.x[:2]


def station(x):
    return Q(round(float(x) * 10**9), 10**9)


def targets(v, c, lo, hi):
    corners = np.array(
        [[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]], object
    )

    def angles(a):
        x, y = (np.array(a, float) - c).T
        return np.arctan2(y, x)

    theta = angles(v)
    alpha = angles(corners)
    gap = theta[None, :] - alpha[:, None]
    pivot = np.abs(np.angle(np.exp(1j * gap))).argmin(1)
    count = (np.roll(pivot, -1) - pivot) % len(v)
    if count.min() < 1 or count.sum() != len(v):
        raise ValueError("noncyclic correspondence")
    walls = np.empty((len(v), 2), object)
    for j, (start, n) in enumerate(zip(pivot, count)):
        ids = (start + np.arange(n + 1)) % len(v)
        a = np.unwrap(theta[ids])
        b = np.unwrap(alpha[[j, (j + 1) % 4]])
        if np.min(np.diff(a)) <= 0:
            raise ValueError("occluded")
        t = np.interp(a[:-1], a[[0, -1]], b)
        k = j % 2
        fixed = 1 - k
        walls[ids[:-1], fixed] = corners[j, fixed]
        u = np.column_stack([np.cos(t), np.sin(t)])
        z = c[k] + (float(corners[j, fixed]) - c[fixed]) * u[:, k] / u[:, fixed]
        walls[ids[:-1], k] = list(map(station, z))
        walls[start] = corners[j]
    return walls


def front(loop, start, end, lo, hi):
    delta = np.array(end, float) - start
    a = np.zeros(len(start))
    b = a + 1
    for _ in range(40):
        t = (a + b) / 2
        p = start + t[:, None] * delta
        inner = distances(p, loop)
        outer = np.minimum(p - np.array(lo, float), np.array(hi, float) - p).min(1)
        a, b = np.where(inner < outer, t, a), np.where(inner < outer, b, t)
    return np.vectorize(station, otypes=[object])(p)


def construct(patches):
    arcs, lo, hi, _ = edges(patches)
    loop, c = guide(arcs)
    starts = np.array([a[0] for a in arcs], float)
    wall = targets(starts, c, lo, hi)
    ridge = front(loop, starts, wall, lo, hi)
    out = []
    for i, arc in enumerate(arcs):
        pair = [i, (i + 1) % len(arcs)]
        mid = ridge[pair]
        inner = np.array(elevate(mid, len(arc) - 1), object)
        out.extend(
            [np.stack((inner, arc), axis=1), np.stack((wall[pair], mid), axis=1)]
        )
    new, low, high, _ = edges(out)
    if not (
        np.array_equal(lo, low)
        and np.array_equal(hi, high)
        and len(new) == len(arcs)
        and all(np.array_equal(a, b) for a, b in zip(new, arcs))
    ):
        raise ValueError("boundary change")
    return out
