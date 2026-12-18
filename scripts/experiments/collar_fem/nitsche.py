"""Frozen two-plane symmetric Nitsche trial. No probe or stress reference."""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from elasticity import MU, LAM, rule, flatten, elastic, vec
from model import maps, shape, gradient
import experiment
from coupling import paired


def normal(k):
    # Retained rear at high depth (-Y), cap at low height (-Z).
    return -np.eye(3)[{2: 1, 1: 2}[k]]


def traction(g, n):
    # (..., spatial derivative, site) -> (..., force, site, component)
    t = LAM * np.einsum("a,...bi->...aib", n, g) + MU * np.einsum(
        "b,...ai->...aib", n, g
    )
    t += MU * np.einsum("ab,...i->...aib", np.eye(3), np.einsum("a,...ai->...i", n, g))
    return t


def complement(h):
    p = h[:, :3] / h[:, 3, None]
    p = p - p.mean(0)
    rigid = np.hstack(
        [
            np.tile(np.eye(3), (len(p), 1)),
            np.cross(np.eye(3), p[:, None, :]).reshape(-1, 3),
        ]
    )
    return la.qr(rigid, mode="full")[0][:, 6:]


def constant(h, faces, q):
    # Use the entire local rational Bernstein space (including functions
    # which vanish on the face but whose normal derivative need not).
    c = np.diag(h[:, 3])
    B, w = rule(64, q)
    _, J, W = maps(B, h)
    dv = w * np.linalg.det(J)
    assert np.min(dv) > 0
    g = flatten(gradient(B, J, W, c))
    K = elastic(g.T @ (g * dv[:, None]))
    H = np.zeros_like(K)
    for k, data in faces.items():
        u = np.vstack([u for u, w in data])
        weights = np.concatenate([w for u, w in data])
        n = normal(k)
        for start in range(0, len(u), 512):
            sl = slice(start, start + 512)
            B = shape(u[sl], 64)
            _, J, W = maps(B, h)
            T = traction(gradient(B, J, W, c), n).reshape(-1, len(K))
            T *= np.sqrt(np.repeat(weights[sl], 3))[:, None]
            H += T.T @ T
    Z = complement(h)
    idx = Z.shape[1] - 1
    value = la.eigh(
        Z.T @ H @ Z, Z.T @ K @ Z, subset_by_index=(idx, idx), eigvals_only=True
    )[0]
    if not np.isfinite(value) or value <= 0:
        raise ValueError("invalid trace spectrum")
    return value


def constants(groups, q):
    spans = {}
    faces = defaultdict(lambda: defaultdict(list))
    for k, a, u, b, v, w in groups:
        for cell, t in [(a, u), (b, v)]:
            spans[id(cell)] = cell[2]
            faces[id(cell)][k].append((t, w))
    return {i: constant(h, faces[i], q) for i, h in spans.items()}


def trace(cell, t, k, first):
    ids, c, h = cell
    B = shape(t, 64)
    x, J, W = maps(B, h)
    # Verify both physical outward normals, including the opposite collar
    # orientation. Both tractions below nevertheless use the SAME n.
    axis = k if first else (2 if k == 2 else 1)
    sign = (1 if k == 2 else -1) * (1 if first else -1)
    outward = sign * np.linalg.inv(J)[:, :, axis]
    outward /= np.linalg.norm(outward, axis=1)[:, None]
    assert np.max(abs(outward - (normal(k) if first else -normal(k)))) < 1e-8
    return x, (B[:, 0] @ c) / W[:, 0, None], gradient(B, J, W, c)


def piece(k, a, u, b, v, w, n, ca, cb):
    x, p, g = trace(a, u, k, True)
    y, r, h = trace(b, v, k, False)
    C = 1 / (1 / ca + 1 / cb)
    ids = np.r_[a[0], n + b[0]]
    z = np.c_[p, -r]
    assert np.max(abs(z.sum(1))) < 1e-12
    active = np.flatnonzero(z.any(0))
    z = z[:, active]
    dw = z.T * w
    G = np.concatenate([g * (C / ca), h * (C / cb)], axis=2)
    # Trial traction times test jump. Its transpose is added globally.
    flux = traction((dw @ G.reshape(len(w), -1)).reshape(len(active), 3, -1), normal(k))
    flux = flux.reshape(len(active) * 3, -1)
    return ids, ids[active], C * (dw @ z), -flux, np.max(abs(x - y)), C


class SparseSum:
    def __init__(self, n):
        self.total = sp.csr_matrix((n, n))
        self.batch = []
        self.size = 0

    def add(self, i, j, v):
        a, b = np.nonzero(v)
        self.batch.append((i[a], j[b], v[a, b]))
        self.size += len(a)
        if self.size > 2000000:
            self.flush()

    def flush(self):
        if self.batch:
            a, b, v = map(np.concatenate, zip(*self.batch))
            self.total += sp.coo_matrix((v, (a, b)), shape=self.total.shape).tocsr()
            self.batch.clear()
            self.size = 0
        return self.total


def interface(ties, charts, f, n, q, surface, quadrature=paired):
    groups = list(quadrature(ties, charts, f, surface))
    print("paired", len(groups), flush=True)
    C = constants(groups, q)
    print("trace constants", len(C), min(C.values()), max(C.values()), flush=True)
    size = n + len(f.nodes)
    pen = SparseSum(size)
    flux = SparseSum(3 * size)
    area = defaultdict(float)
    worst = 0.0
    bounds = []
    weights = []
    for k, a, u, b, v, w in groups:
        idx, active, p, d, error, c = piece(k, a, u, b, v, w, n, C[id(a)], C[id(b)])
        area[k] += w.sum()
        bounds.append(c)
        weights.append(c / C[id(a)])
        worst = max(worst, error)
        pen.add(active, active, p)
        flux.add(vec(active), vec(idx), d)
    assert worst < 1e-7
    D = flux.flush()
    P = sp.kron(pen.flush(), sp.eye(3), format="csr")
    data = dict(
        tie_area=list(area.values()),
        match=worst,
        trace_range=[min(C.values()), max(C.values())],
        harmonic_range=[min(bounds), max(bounds)],
        rear_weight_range=[min(weights), max(weights)],
    )
    return (P + P.T) * 0.5, D + D.T, data


runs = [(1, 6, 14, [2]), (2, 6, 14, [2]), (2, 9, 20, [2, 20, "spring"])]


def run(folder, quadrature=paired):
    folder.mkdir(exist_ok=True, parents=True)
    base = experiment.prepare()
    for level, q, surface, factors in runs:
        K, clamp, f, data, charts, front = experiment.bulk(base, level, q)
        P, D, meta = interface(
            base[2], charts, front, data["rear"], q, surface, quadrature
        )
        for factor in factors:
            path = folder / f"{level}-{q}-{factor}.npz"
            experiment.solve(
                K,
                P,
                clamp,
                f,
                dict(data, **meta),
                2 if factor == "spring" else factor,
                path,
                consistency=None if factor == "spring" else D,
            )
        del K, P, D, charts, front


if __name__ == "__main__":
    run(Path(sys.argv[1]))
