"""Intersect smooth guide fibres with native cubic arcs. No fitted wall surrogate."""

import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import BSpline
from material_intervals import require
from couple import rule


def trace(b, arcs, u):
    # Use the nearest sampled points only to seed the two-variable solve.
    b.r.extrapolate = True
    sample = np.linspace(0, 1, 65)
    pts = np.stack([a(sample) for a in arcs])
    tree = cKDTree(pts.reshape(-1, 2))
    start = b.plane(u, np.zeros_like(u), geom=True)[0]
    _, index = tree.query(start, k=3)
    i, t = np.divmod(index, len(sample))
    t = sample[t]
    r = np.zeros_like(t)
    net = np.array([a.c for a in arcs])[i]
    basis = BSpline(arcs[0].t, np.eye(4), 3)

    def evaluate():
        curve = np.einsum("ijk,ijkl->ijl", basis(t), net)
        tang = np.einsum("ijk,ijkl->ijl", basis(t, 1), net)
        p, j = b.plane(np.repeat(u, i.shape[1]), r.ravel(), geom=True)
        return curve - p.reshape(curve.shape), np.stack(
            [j[:, 1].reshape(tang.shape), -tang], axis=-1
        )

    for _ in range(10):
        v, j = evaluate()
        step = np.linalg.solve(j, v[..., None])[..., 0]
        r += step[:, :, 0]
        t += step[:, :, 1]
    e = np.linalg.norm(evaluate()[0], axis=2)
    inside = (t >= 0) & (t <= 1) & (e < 1e-9)
    require(inside.any(axis=1).all(), "native intersection not found")
    best = np.arange(len(u)), inside.argmax(1)
    require(
        np.max(np.where(inside, abs(r - r[best][:, None]), 0)) < 1e-9, "ambiguous fibre"
    )
    return r[best], float(e[best].max())


def cut_rule(b, q, traces):
    u, w = rule(b.u.t, q)
    r, v = rule(b.r.t[b.r.t <= b.end], q)
    start, err = trace(b, traces.side, u)
    # Transform the first subinterval only. Preserve every interior knot.
    width = np.unique(b.r.t)[1] / 3
    require(np.max(abs(start)) < min(width, 1 / 1024), "trace outside extension")
    first = r < width
    grid = np.tile(r, (len(u), 1))
    weights = np.outer(w, v)
    grid[:, first] += start[:, None] * (1 - r[first] / width)
    weights[:, first] *= 1 - start[:, None] / width
    ab = np.stack([np.broadcast_to(u[:, None], grid.shape), grid], axis=-1).reshape(
        -1, 2
    )
    print("cut", len(u), start.min(), start.max(), err, flush=True)
    return ab, weights.ravel()


if __name__ == "__main__":
    import sys
    from native_domain import setup
    from couple import build

    _, _, traces, st = setup()
    build(int(sys.argv[1]), st, lambda b, q: cut_rule(b, q, traces))
