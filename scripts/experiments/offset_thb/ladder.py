"""Geometry marks, nonuniform open Q2 truncation and interlevel transfer."""

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import BSpline
from material_intervals import axes, require


def markers(arcs):
    p, score = [], []
    t = np.linspace(0, 1, 4097)
    for c in arcs:
        a, b = c(t, 1), c(t, 2)
        k = abs(a[:, 0] * b[:, 1] - b[:, 0] * a[:, 1]) / np.linalg.norm(a, axis=1) ** 3
        p.append(c(t[k.argmax()]))
        score.append(k.max())
    return np.array(p)[np.array(score) >= max(score) / 2]


def insert(s, knots):
    for m in np.unique(knots):
        s = s.insert_knot(m)
    return BSpline(s.t, np.eye(len(s.c)), 2, extrapolate=False), sp.csr_matrix(s.c)


def greville(s):
    return (s.t[1:-2] + s.t[2:-1]) / 2


def windows(s, marks, bounds, width):
    t = np.unique(s.t)
    centers = np.arange(len(t) - 1) + 0.5
    add, spans = [], []
    for point, (lo, hi) in zip(marks, bounds):
        inside = np.where((t[:-1] >= lo) & (t[1:] <= hi))[0]
        at = np.interp(point, t, np.arange(len(t)))
        select = inside[np.argsort(abs(centers[inside] - at))[:width]]
        require(len(select) == width, "too few cells")
        spans.append([t[select.min()], t[select.max() + 1]])
        add.extend((t[select] + t[select + 1]) / 2)
    fine, transfer = insert(s, add)
    return fine, transfer, spans


def ladder(d, depth=3):
    x, y, z = axes(d)
    t = np.unique(z.t)
    z, _ = insert(z, [(t[0] + t[1]) / 2, (t[-2] + t[-1]) / 2])
    t = np.unique(y.t)
    y, _ = insert(y, t[0] + (t[1] - t[0]) * np.array([0.25, 0.5]))
    points = markers(d.side)
    bx = [d.box[0]] * len(points)
    bz = [d.box[2]] * len(points)
    E = sp.eye(len(x.c) * len(z.c), format="csr")
    coords = (
        np.array(np.meshgrid(greville(x), greville(z), indexing="ij")).reshape(2, -1).T
    )
    stages = []
    for k in range(depth):
        x, px, bx = windows(x, points[:, 0], bx, 6)
        z, pz, bz = windows(z, points[:, 1], bz, 5)
        T = sp.kron(px, pz, format="csr") @ E
        new = np.zeros((len(x.c), len(z.c)), bool)
        for (a, b), (c, e) in zip(bx, bz):
            sx = (x.t[:-3] >= a) & (x.t[3:] <= b)
            sz = (z.t[:-3] >= c) & (z.t[3:] <= e)
            new |= np.outer(sx, sz)
        new = new.ravel()
        cut = sp.diags((~new).astype(float)) @ T
        alive = np.unique(cut.indices)
        ids = np.flatnonzero(new)
        prolong = sp.vstack(
            [sp.eye(T.shape[1], format="csr")[alive], T[ids]], format="csr"
        )
        E = sp.hstack(
            [cut[:, alive], sp.eye(len(new), format="csc")[:, ids]], format="csr"
        )
        coords = prolong @ coords
        target = (
            np.array(np.meshgrid(greville(x), greville(z), indexing="ij"))
            .reshape(2, -1)
            .T
        )
        np.testing.assert_allclose(E @ coords, target, atol=1e-12, rtol=0)
        np.testing.assert_allclose(E.sum(1), 1, atol=1e-14, rtol=0)
        require(
            E.data.min() > 0
            and (E @ prolong - T).max() < 1e-13
            and (E @ prolong - T).min() > -1e-13,
            "transfer",
        )
        stages.append(((x, y, z), E, coords, prolong, np.array([bx, bz])))
    return stages


if __name__ == "__main__":
    from material_intervals import inputs

    for s, E, c, P, rect in ladder(inputs()[0]):
        print([len(a.c) for a in s], E.shape, E.nnz, P.shape, rect)
