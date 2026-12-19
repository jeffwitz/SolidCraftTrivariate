"""Evaluate raw strains at physical points; inspect both sides of spline faces."""

import numpy as np
from scipy.spatial import cKDTree
from material_intervals import require, quad, axes
from bands import Band


def stress(g, mat):
    nu = mat["poisson"]
    mu = mat["young_mpa"] / (2 * (1 + nu))
    return mu * (
        g
        + g.swapaxes(-1, -2)
        + 2
        * nu
        / (1 - 2 * nu)
        * np.trace(g, axis1=-2, axis2=-1)[:, None, None]
        * np.eye(3)
    )


def inverse(b, p):
    t = np.mgrid[0:1:129j, 0 : b.end : 33j].reshape(2, -1).T
    start = b.plane(*t.T, geom=True)[0]
    tree = cKDTree(start)
    uv = t[tree.query(p)[1]]
    for _ in range(12):
        x, j = b.plane(*uv.T, geom=True)
        step = np.linalg.solve(j.transpose(0, 2, 1), (p - x)[..., None])[..., 0]
        uv = np.clip(uv + step, 0, [1, b.end])
    x = b.plane(*uv.T, geom=True)[0]
    ok = np.linalg.norm(x - p, axis=1) < 1e-9
    require(
        np.all(np.any((uv[~ok] == 0) | (uv[~ok] == [1, b.end]), axis=1)),
        "inverse stalled",
    )
    # Points out of support must also be outside a separate polygonal boundary.
    from matplotlib.path import Path

    u = np.linspace(0, 1, 4097)
    r = b.end * u
    edge = np.vstack(
        [
            np.c_[u, r * 0],
            np.c_[u * 0 + 1, r],
            np.c_[1 - u, r * 0 + b.end],
            np.c_[u * 0, b.end - r],
        ]
    )
    outline = b.plane(*edge.T, geom=True)[0]
    require(np.array_equal(ok, Path(outline).contains_points(p)), "ambiguous station")
    return uv, ok


def band_values(b, control, t):
    a, r, y = t.T
    x, _, (v, dx, dz) = b.plane(a, r)
    W = b.depth(y, 0)
    dW = b.depth(y, 1)

    def evaluate(V, w):
        return np.einsum("pi,ijc,pj->pc", V, control, w, optimize=True)

    return (
        np.c_[x[:, 0], y, x[:, 1]],
        evaluate(v, W),
        np.stack([evaluate(dx, W), evaluate(v, dW), evaluate(dz, W)], axis=-1),
    )


def bulk(s, net, p):
    g = []
    for k in range(3):
        line = [a(p[:, i], int(i == k)) for i, a in enumerate(s)]
        g.append(np.einsum("pi,pj,pk,ijkc->pc", *line, net, optimize="greedy"))
    return np.stack(g, axis=-1)


def faces(b, coeff, mat):
    # At common physical XYZ the global C1 quadratic cancels identically.
    knots = [
        np.unique(b.u.t),
        np.unique(b.r.t[b.r.t <= b.end]),
        np.unique(b.y0 + (b.y1 - b.y0) * b.y.t),
    ]
    maxes = np.zeros(4)
    count = 0
    for k, edges in enumerate(knots):
        points = [quad(z, 3)[0] for z in knots]
        for i, knot in enumerate(edges):
            if k == 1 and i == 0:
                continue  # physical wall
            points[k] = [knot]
            t = np.stack(np.meshgrid(*points, indexing="ij"), axis=-1).reshape(-1, 3)
            count += len(t)
            for block in np.array_split(t, 1 + len(t) // 1024):
                sides = []
                for sign in (-1, 1):
                    if (not i and sign < 0) or (i == len(edges) - 1 and sign > 0):
                        p = b.plane(*block[:, :2].T, geom=True)[0]
                        sides.append(
                            [
                                np.c_[p[:, 0], block[:, 2], p[:, 1]],
                                np.zeros_like(block),
                                np.zeros((len(block), 3, 3)),
                            ]
                        )
                        continue
                    t0 = block.copy()
                    t0[:, k] = np.nextafter(knot, sign * np.inf)
                    x, u, g = band_values(b, coeff, t0)
                    sides.append([x, u, stress(g, mat)])
                gap, du, ds = [a - c for a, c in zip(*sides)]
                j = b.plane(*block[:, :2].T, geom=True)[1]
                n = np.zeros_like(block)
                if k == 2:
                    n[:, 1] = 1
                else:
                    n[:, [0, 2]] = np.linalg.inv(j)[:, :, k]
                n /= np.linalg.norm(n, axis=1)[:, None]
                maxes = np.maximum(
                    maxes,
                    [
                        np.linalg.norm(v.reshape(len(v), -1), axis=1).max()
                        for v in (gap, du, ds, np.einsum("pij,pj->pi", ds, n))
                    ],
                )
    return dict(
        count=count,
        maxima=maxes.tolist(),
        passed=bool(np.all(maxes <= [1e-7, 1e-7, 1e-5, 1e-5])),
    )


def measure(d, mat, xyz, tag):
    p = (xyz.reshape(-1, 3) - d.origin) @ d.axes.T
    v = np.load(tag + ".npy").reshape(-1, 3)
    s = list(axes(d))
    dims = [len(a.c) for a in s]
    n = np.prod(dims)
    net = v[:n].reshape(*dims, 3)
    v = v[n:]
    g = np.vstack([bulk(s, net, block) for block in np.array_split(p, 32)])
    info = []
    if len(v):
        for clear in (False, True):
            b = Band(d, clear)
            ctrl = v[: b.n].reshape(-1, b.shape[-1], 3)
            v = v[b.n :]
            ids = np.flatnonzero(
                (p[:, 1] > b.y0)
                & (p[:, 1] < b.y1)
                & (p[:, 0] >= b.net[:, 0].min())
                & (p[:, 0] <= b.net[:, 0].max())
            )
            uv, ok = inverse(b, p[ids][:, [0, 2]])
            ids = ids[ok]
            t = np.c_[uv[ok], p[ids, 1]]
            x, _, grad = band_values(b, ctrl, t)
            require(np.max(abs(x - p[ids])) < 1e-9, "inverse")
            g[ids] += grad
            info.append(dict(stations=len(ids), **faces(b, ctrl, mat)))
    require(not len(v) and np.isfinite(g).all(), "invalid field")
    return stress(g, mat).reshape(*xyz.shape, 3), info
