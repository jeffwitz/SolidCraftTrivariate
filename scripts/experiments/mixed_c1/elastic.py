"""Dense pure-Neumann patch solver. Forces integrated on the actual exterior."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import scipy.linalg as la

from chart import axes, x


@lru_cache(None)
def rule(n, kind, extended=False):
    # Duffy transformations on the simplex factors only.
    if extended:
        import mpmath as mp

        with mp.workdps(32):
            a, w = (
                np.array([str(t) for t in values], np.longdouble)
                for values in mp.gauss_quadrature(n, "legendre")
            )
    else:
        a, w = np.polynomial.legendre.leggauss(n)
    t = (a + 1) / 2
    dim = 2 if kind == "surface" else 3
    coords = np.stack(np.meshgrid(*([t] * dim), indexing="ij"), axis=-1).reshape(
        -1, dim
    )
    weights = np.prod(np.meshgrid(*([w / 2] * dim), indexing="ij"), axis=0).ravel()
    if kind != "hex":
        coords[:, 1] *= 1 - coords[:, 0]
        weights *= 1 - coords[:, 0]
        if kind not in ("prism", "surface"):
            coords[:, 2] *= 1 - coords[:, 0] - coords[:, 1]
            weights *= 1 - coords[:, 0] - coords[:, 1]
    return coords, weights


def quadrature(mesh, cell, n):
    frame = np.array(mesh.frames[cell], float)
    m = frame[1:] - frame[0]
    points, weights = rule(n, cell[1], getattr(mesh, "extended", False))
    det = la.det(m)
    if det <= 0:
        raise ValueError("reversed cell")
    return frame[0] + points @ m, weights * det


def exterior(mesh):
    # Faces in the unmirrored unit span; the base is covered internally.
    for i, span in enumerate(mesh.spans):
        a, h, b = map(float, (span.a, span.h, span.b))
        A, B, D, E, C, S = (
            (0, 0, 0),
            (1, 0, 0),
            (0, 0, -1),
            (1, 0, -1),
            (0, 0, b),
            (a, h, 0),
        )
        Ap, Bp, Dp, Ep, Cp = [(x, -1, z) for x, _, z in (A, B, D, E, C)]
        faces = [
            ("hex", [Ap, Bp, Ep, Dp]),
            ("hex", [D, E, Ep, Dp]),
            ("prism", [Ap, Bp, Cp]),
            ("prism", [B, C, Cp, Bp]),
            ("near", [A, D, S]),
            ("far", [D, E, S]),
            ("far", [E, B, S]),
            ("cap", [B, C, S]),
            ("cap", [C, A, S]),
        ]
        for high, outer in ((False, i == 0), (True, i + 1 == len(mesh.spans))):
            if outer:
                if high == mesh.mirror[i]:
                    faces.extend([("hex", [A, D, Dp, Ap]), ("prism", [A, C, Cp, Ap])])
                else:
                    faces.append(("hex", [B, E, Ep, Bp]))
        lo, hi = map(float, mesh.cuts[i : i + 2])
        rev = mesh.mirror[i]
        for name, face in faces:
            pts = np.array(face, float)
            pts[:, 0] = (hi if rev else lo) + (lo - hi if rev else hi - lo) * pts[:, 0]
            interior = np.array(mesh.frames[i, name], float).mean(0)
            for k in range(1, len(face) - 1):
                tri = pts[[0, k, k + 1]]
                normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
                if normal @ (interior - tri[0]) > 0:
                    tri = tri[[0, 2, 1]]
                yield (i, name), tri


class Field:
    def __init__(self, mesh, cell, index):
        self.ids = np.array([index[k] for k in mesh.columns[cell]])
        polys = [mesh.w, *mesh.xyz[cell], *mesh.columns[cell].values()]
        # Shift exactly before floating evaluation (late spans, narrow cells).
        start = mesh.cuts[cell[0]]
        self.start = float(start)
        polys = [p.compose(x, x + start) for p in polys]
        rows = [polys] + [[p.diff(t) for p in polys] for t in axes]
        powers = sorted({m for row in rows for p in row for m in p})
        self.ijk = np.array(powers).T
        self.coef = np.array(
            [[[float(p.get(m, 0)) for p in row] for row in rows] for m in powers]
        ).reshape(len(powers), -1)

    def evaluate(self, pts):
        pts = pts - [self.start, 0, 0]
        u, v, w = self.ijk
        tables = [np.polynomial.polynomial.polyvander(a, 4) for a in pts.T]
        mon = tables[0][:, u] * tables[1][:, v] * tables[2][:, w]
        q = (mon @ self.coef).reshape(len(pts), 4, -1)
        W = q[:, 0, :1]
        xyz = q[:, 0, 1:4] / W
        N = q[:, 0, 4:] / W**2
        dW = q[:, 1:, :1]
        J = (q[:, 1:, 1:4] - dW * xyz[:, None, :]) / W[:, None, :]
        if not (np.all(W > 0) and np.all(np.linalg.det(J) > 0)):
            raise ValueError("invalid map")
        D = (q[:, 1:, 4:] - 2 * dW * W[:, None, :] * N[:, None, :]) / W[:, None, :] ** 2
        return xyz, J, N, np.linalg.inv(J) @ D


def stiffness(G, w, lam, mu):
    # (i alpha,j beta): mu delta_ab grad Ni . grad Nj +
    # lambda Ni,a Nj,b + mu Ni,b Nj,a.
    grad = G.transpose(0, 2, 1).reshape(len(w), -1)
    prod = grad.T @ (w[:, None] * grad)
    block = prod.reshape(G.shape[-1], 3, -1, 3)
    gram = np.trace(block, axis1=1, axis2=3)
    K = lam * prod + mu * (
        np.kron(gram, np.eye(3)) + block.transpose(0, 3, 2, 1).reshape(prod.shape)
    )
    return K, gram


def rigid(X):
    out = np.zeros((len(X), 3, 6))
    out[:, :, :3] = np.eye(3)
    out[:, :, 3:] = np.cross(np.eye(3)[None, :, :], X[:, None, :]).transpose(0, 2, 1)
    return out


@dataclass
class Solution:
    fields: dict
    controls: np.ndarray
    residual: np.ndarray
    condition: float
    work: np.ndarray

    def sample(self, cell, points):
        f = self.fields[cell]
        X, _, N, G = f.evaluate(points)
        c = self.controls[f.ids]
        return X, np.einsum("pi,iar->par", N, c), np.einsum("pbi,iar->pabr", G, c)


def quotient(K, H, M, F):
    # Scale with a scalar H1 Gram factor. Project only the six moment
    # constraints (orthogonality to rigid fields), never pin outer faces.
    L = la.cholesky(H, lower=True)
    B = np.kron(la.solve_triangular(L, np.eye(len(L)), lower=True).T, np.eye(3))
    Q, R = la.qr(B.T @ M, mode="full")
    if np.linalg.matrix_rank(R[:6]) != 6:
        raise ValueError("rigid moment rank")
    T = B @ Q[:, 6:]
    A = T.T @ K @ T
    A = (A + A.T) / 2
    eig = la.eigvalsh(A)
    if eig[0] <= 0:
        raise ValueError("not positive definite on quotient")
    u = T @ la.solve(A, T.T @ F, assume_a="pos")
    if K.dtype == np.longdouble:
        u = u.astype(np.longdouble)
        u += T @ la.solve(A, T.T @ (F - K @ u), assume_a="pos")
    return u, eig[-1] / eig[0]


def solve(mesh, n, E, nu, body, traction, *, residual_limit):
    mesh.audit()
    if not (0 < residual_limit < 1 and E > 0 and -1 < nu < 0.5 and n >= 5):
        raise ValueError("invalid material or rule")
    return integrate(mesh, n, E, nu, body, traction, residual_limit, Field, exterior)


def integrate(mesh, n, E, nu, body, traction, residual_limit, evaluator, boundary):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    m = len(mesh.keys)
    index = {k: i for i, k in enumerate(mesh.keys)}
    fields = {c: evaluator(mesh, c, index) for c in mesh.frames}
    dtype = np.longdouble if getattr(mesh, "extended", False) else float
    K = np.zeros((3 * m, 3 * m), dtype=dtype)
    H = np.zeros((m, m))
    M = np.zeros((m, 3, 6))
    F = None
    for cell, f in fields.items():
        pts, wt = quadrature(mesh, cell, n)
        X, J, N, G = f.evaluate(pts)
        w = (
            wt * np.einsum("ij,ij->i", np.cross(J[:, 0], J[:, 1]), J[:, 2])
            if dtype == np.longdouble
            else wt * np.linalg.det(J)
        )
        block, gram = stiffness(G, w, lam, mu)
        ids = (3 * f.ids[:, None] + np.arange(3)).ravel()
        K[np.ix_(ids, ids)] += block
        H[np.ix_(f.ids, f.ids)] += gram + N.T @ (w[:, None] * N)
        M[f.ids] += np.einsum("pi,paj,p->iaj", N, rigid(X), w, optimize=True)
        loads = body(X)
        if F is None:
            F = np.zeros((m, 3, loads.shape[-1]), dtype=dtype)
        F[f.ids] += np.einsum("pi,par,p->iar", N, loads, w, optimize=True)
    uv, w = rule(n, "surface", dtype == np.longdouble)
    for cell, tri in boundary(mesh):
        f = fields[cell]
        tan = tri[1:] - tri[0]
        X, J, N, _ = f.evaluate(tri[0] + uv @ tan)
        a = tan @ J
        area = np.cross(a[:, 0], a[:, 1])
        norm = la.norm(area, axis=1)
        loads = traction(X, area / norm[:, None])
        F[f.ids] += np.einsum("pi,par,p->iar", N, loads, w * norm, optimize=True)
    F = F.reshape(3 * m, -1)
    u, kappa = quotient(K, H, M.reshape(3 * m, 6), F)
    res = la.norm(K @ u - F, axis=0) / la.norm(F, axis=0)
    if not np.all(res <= residual_limit):
        raise ValueError("unbalanced or unresolved load")
    return Solution(fields, u.reshape(m, 3, -1), res, kappa, (F * u).sum(axis=0) / 2)
