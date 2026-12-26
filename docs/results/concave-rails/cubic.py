"""Analysis-only cubic extraction on the archived macro spans."""

from functools import lru_cache
from itertools import product
from fractions import Fraction as F
import numpy as np
from scipy.interpolate import BSpline
import scipy.sparse as sp
from recipe import build, cuts, contact
from mesh import quadrature
from slot_field import lam, mu


def clustered(n, end=1):
    x = [F(i, n) for i in range(n + 1)]
    x = [(t + 9 * t**3) / 10 for t in x]
    if end:
        x = [1 - t for t in x[::-1]]
    return tuple(zip(x, x[1:]))


@lru_cache(None)
def axis(grid, mult):
    knots = [float(a) for a, b in grid[1:]]
    ends = np.repeat([0.0, 1.0], 4)
    elevate = np.array([[3, 0, 0], [1, 2, 0], [0, 2, 1], [0, 0, 3]]) / 3
    spline = BSpline(ends, elevate, 3)
    for t in knots:
        spline = spline.insert_knot(t, mult)
    N = len(spline.c)
    extract = BSpline(spline.t, np.eye(N), 3)
    if mult < 3:
        for t in knots:
            extract = extract.insert_knot(t, 3 - mult)
    seg = []
    for i, interval in enumerate(grid):
        sl = slice(i * mult, i * mult + 4)
        seg.append((interval, sl, extract.c[3 * i : 3 * i + 4, sl]))
    return spline.c, seg


def tag(index, addr, sizes):
    i, j, k = addr
    u, v, w = index
    a, b, c = sizes
    I = a * i + u
    J = sum(b[:j]) + v
    if j == 3:
        if v == a:
            J = 0
        elif I == a:
            I, J = 2 * a - v, 0
        else:
            J = -1 - v
    return (I, J, sum(c[:k]) + w)


def rows(ids, net, B, C):
    # Reverse both transverse directions. Map each cubic numerator to a
    # quadratic with the same corner value and first and second derivatives.
    D = np.array([[1.0, 0, 0, 0], [-0.5, 1.5, 0, 0], [1, -3, 3, 0]])
    M = np.kron(D, D) @ B[::-1, ::-1]
    for line, H in zip(
        ids[:, ::-1, ::-1].reshape(4, 16), net[:, ::-1, ::-1].reshape(4, 16, 4)
    ):
        w = H[:, 3]
        eq = C @ (M * w[None, :] / (M @ w)[:, None])
        pivot = [4, 5]
        eq = np.linalg.solve(eq[:, pivot], eq)
        assert np.max(abs(eq @ (H[:, :3] / w[:, None]))) < 1e-9
        for r, p in zip(eq, pivot):
            yield (
                line[p],
                {n: -v for n, v in zip(line, r) if n not in line[pivot] and v != 0},
            )


def assemble_grid(case, m, mult, along=2, trace_weights=None, height=None):
    pieces, _, _ = build(case, 1, 0, 1, True, 1, True)
    n = m // 2
    g = [
        cuts(n),
        clustered(m),
        clustered(n, 0),
        cuts(along) if isinstance(along, int) else along,
    ]
    sizes = [len(axis(x, mult)[0]) - 1 for x in g]
    a = sizes[-1]
    nodes = {}
    pts = []
    deps = {}
    elements = []
    faces = {}
    for H, _, _, _, _, addr in pieces:
        i, j, k = addr[:3]
        grids = [
            axis(x, mult)
            for x in (g[-1], g[j], height.get(k, g[k]) if height else g[k])
        ]
        (A, B, C), spans = zip(*grids)
        h = np.einsum(
            "ai,bj,ck,ijkd->abcd", A, B, C, H.reshape(3, 3, 3, 4), optimize=True
        )
        ids = np.empty(h.shape[:3], int)
        for pos in np.ndindex(ids.shape):
            t = tag(pos, (i, j, k), (a, sizes, sizes))
            node = nodes.setdefault(t, len(nodes))
            ids[pos] = node
            if trace_weights is not None and j == 2 and pos[1] == 0:
                trace_weights[i, t[2], pos[0]] = h[pos][3]
            x = h[pos][:3] / h[pos][3]
            if node == len(pts):
                pts.append(x)
            else:
                assert np.max(abs(pts[node] - x)) < 1e-10
        for ax, s in product(range(3), (0, -1)):
            face = np.take(ids, s, axis=ax).ravel()
            W = np.take(h[..., 3], s, axis=ax).ravel()
            order = np.argsort(face)
            key = tuple(face[order])
            weights = W[order] / W[order[0]]
            assert np.max(abs(faces.setdefault(key, weights) - weights)) < 1e-10
        for (u, s, U), (v, t, V), (w, r, W) in product(*spans):
            ix = (s, t, r)
            corner = j == 1 and k == 1 and v[1] == w[1] == 1
            pressure = j == 2 and k == 2 and w[1] == 1
            vw = np.kron(V, W)
            if corner:
                eq = contact(F(2), F(2), 1 - v[0], 1 - w[0], True)[0].astype(float)
                for p, coeff in rows(ids[ix], h[ix], vw, eq):
                    assert deps.setdefault(p, coeff) == coeff
            E = np.kron(U, vw)
            local = h[ix].reshape(64, 4)
            bez = E @ local
            R = E * local[:, 3] / bez[:, 3, None]
            elements.append(
                (bez, ids[ix].ravel(), R, corner, pressure, (i, j, k, u, v, w))
            )
    assert len(deps) == 2 * (2 * a + 1)
    return elements, np.array(pts), nodes, deps, a


def prolong(case, X, nodes, deps, a):
    # Scalar contact elimination followed by vector restraints and sector rotation.
    free = np.setdiff1d(np.arange(len(X)), list(deps))
    assert all(deps.keys().isdisjoint(d) for d in deps.values())
    P = sp.eye(len(X), format="lil")
    for p, d in deps.items():
        P[p, p] = 0
        for j, c in d.items():
            P[p, j] = c
    P = P.tocsr()[:, free]
    affine = np.column_stack([X, np.ones(len(X))])
    assert abs(P @ affine[free] - affine).max() < 1e-9
    tags = list(nodes)
    keys = {}
    I = []
    J = []
    V = []
    fixed = np.zeros(X.shape, bool)
    fixed[abs(X[:, 2]) < 1e-10] = True
    if case in ("side", "end"):
        fixed[abs(X[:, 1]) < 1e-10, 1] = True
    if case == "side":
        fixed[abs(X[:, 0]) < 1e-10, 1:] = True
    if case == "step":
        fixed[(abs(X[:, 1]) < 1e-10) | (abs(X[:, 1] - 10) < 1e-10), 1] = True
    if case == "pocket":
        for d in (0, 1):
            fixed[abs(X[:, d]) < 1e-10, d] = True
    for i, p in enumerate(free):
        u, j, k = tags[p]
        wrap = case == "boss" and u == 2 * a
        target = nodes[0, j, k] if wrap else p
        if wrap:
            assert abs(X[p] - X[target][[1, 0, 2]] * [-1, 1, 1]).max() < 1e-10
        for d in range(3):
            if fixed[p, d]:
                continue
            axis = (1, 0, 2)[d] if wrap else d
            I.append(3 * i + d)
            J.append(keys.setdefault((target, axis), len(keys)))
            V.append(-1 if wrap and d == 0 else 1)
    L = sp.csr_matrix((V, (I, J)), shape=(3 * len(free), len(keys)))
    T = (sp.kron(P, sp.eye(3), format="csr") @ L).tocsr()
    assert not T[fixed.ravel()].nnz
    return T, fixed


def stiffness(elements, X, q, vary):
    f = np.zeros_like(X)
    volume = 0.0
    K = sp.csr_matrix((X.size, X.size))
    batch = []
    for no, (h, ids, R, corner, pressure, _) in enumerate(elements):
        H = h.reshape(4, 4, 4, 4)
        G, w = quadrature(H, q, corner=corner)
        volume += w.sum()
        D = (G.transpose(0, 2, 1) @ R).transpose(1, 2, 0).reshape(192, -1)
        T = ((D * w) @ D.T).reshape(3, 64, 3, 64)
        ke = lam * T + mu * T.transpose(2, 1, 0, 3)
        L = mu * sum(T[i, :, i, :] for i in range(3))
        for i in range(3):
            ke[i, :, i, :] += L
        idx = (ids[None, :] * 3 + np.arange(3)[:, None]).ravel().astype(np.int32)
        batch.append((idx.repeat(192), np.tile(idx, 192), ke.ravel()))
        if len(batch) == 128 or no + 1 == len(elements):
            i, j, v = map(np.concatenate, zip(*batch))
            K += sp.coo_matrix((v, (i, j)), shape=K.shape).tocsr()
            batch = []
        if pressure:
            B, ds = quadrature(H, q, (2, 1))
            N = B @ R
            if vary:
                ds *= 1 + 0.2 * np.cos(np.pi * (N @ X[ids, 1:2]) / 10)
            f[ids] -= N.T @ ds
    return K, f.ravel(), volume
