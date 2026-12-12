"""Diagnostic on the two original spherical spans. Distances s,t inward."""

import json
import math
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

P = json.load(open(sys.argv[1]))["body"]["parents"]
# This diagnostic deliberately targets the two spherical spans of the
# documented stock round, in their original (u,v,w) parameter orientation.
spans = []
for parent in P:
    if parent["shape"] != [7, 3, 7] or parent["degrees"] != [3, 2, 3]:
        continue
    net = np.array(parent["controls"], dtype=object).reshape(7, 3, 7, 4)
    for off in (0, 3):
        edge = net[off : off + 4, -1, -1, :]
        if all((a[:3] * edge[0, 3] == edge[0, :3] * a[3]).all() for a in edge):
            spans.append((parent, off))
assert len(spans) == 2


def B(n, x):
    return np.stack(
        [math.comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1)], 1
    )


def D(n, x):
    b = B(n - 1, x)
    return n * (np.pad(b, ((0, 0), (1, 0))) - np.pad(b, ((0, 0), (0, 1))))


def test(p, off, q, duffy):
    x, w = leggauss(q)
    x = (1 + x) / 2
    w = w / 2
    u, s, t = [a.ravel() for a in np.meshgrid(x, x, x, indexing="ij")]
    wt = np.einsum("i,j,k->ijk", w, w, w).ravel()
    if duffy:
        wt = np.tile(wt * s, 2)
        u = np.tile(u, 2)
        s, t = np.r_[s, s * t], np.r_[s * t, s]
    h = np.array(p["controls"], float).reshape(7, 3, 7, 4)[off : off + 4, ::-1, 6:2:-1]

    def ev(a, b, c):
        return np.einsum("ni,nj,nk,ijkd->nd", a, b, c, h, optimize=True)

    a, b, c = B(3, u), B(2, s), B(3, t)
    H = ev(a, b, c)

    def col(g):
        return (g[:, :3] - g[:, 3:] * H[:, :3] / H[:, 3:]) / H[:, 3:]

    J = np.stack(
        [col(ev(D(3, u), b, c)), col(ev(a, D(2, s), c)), col(ev(a, b, D(3, t)))], 2
    )
    det = np.linalg.det(J)
    assert det.min() > 0

    def energy(f, df):
        grad = np.stack([df * (1 - s) * (1 - t), -f * (1 - t), -f * (1 - s)], 1)
        g = np.einsum("ni,nij->nj", grad, np.linalg.inv(J))
        return wt @ (det * ((g * g).sum(1) + 2 * g[:, 0] ** 2))

    return energy(u, 1.0), energy(1.0, 0.0)


for q in (4, 8, 12, 16, 24, 32):
    for d in (False, True):
        print(q, d, *np.sum([test(p, j, q, d) for p, j in spans], 0), flush=True)
