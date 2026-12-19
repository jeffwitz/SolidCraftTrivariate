"""Local test: clamp the artificial transition and pressurize the cut wall."""

from itertools import product
import numpy as np
from scipy import sparse
from trace_lift import stiffness
from scipy.sparse.linalg import spsolve
from history import require


def rule(s, q):
    z, w = np.polynomial.legendre.leggauss(q)
    t = np.unique(s.t)
    for a, b in zip(t, t[1:]):
        x = a + (b - a) * (1 + z) / 2
        N = s(x)
        active = np.flatnonzero(N.max(0) > 0)
        yield active, N[:, active], s(x, 1)[:, active], w * (b - a) / 2


def tensor(*v):
    return np.kron(np.kron(*v[:2]), v[2])


def assemble(space, q, material, pressure):
    n = len(space.ctrl)
    K = sparse.csr_matrix((3 * n, 3 * n))
    F = np.zeros((n, 3))
    rows = []
    cols = []
    coeff = []
    volume = condition = 0.0
    spans = [list(rule(s, q)) for s in space.axes]
    total = np.prod(list(map(len, spans)))
    for h, blocks in enumerate(product(*spans)):
        indices, N, d, w = zip(*blocks)
        loc = space.ids[np.ix_(*indices)].ravel()
        E = space.P[loc]
        ids = np.unique(E.indices)
        T = E[:, ids].toarray()
        B = np.stack(
            [tensor(*[d[k] if k == j else N[k] for k in range(3)]) for j in range(3)],
            axis=2,
        )
        X = T @ space.ctrl[ids]
        J = (X - X[0]).T @ B
        det = np.linalg.det(J)
        require(np.all(det > 0), "folded geometry")
        condition = max(condition, np.linalg.cond(J).max())
        dw = det * tensor(*w)
        volume += dw.sum()
        local = stiffness(T.T @ B @ np.linalg.inv(J), dw, material)
        if indices[1][0] == 0:
            wall = [N[0], np.eye(4)[:1], N[2]]
            xu = tensor(d[0], *wall[1:]) @ X
            xw = tensor(*wall[:2], d[2]) @ X
            traction = pressure * np.cross(xw, xu)
            F[ids] += T.T @ tensor(*wall).T @ (np.kron(w[0], w[2])[:, None] * traction)
        ix = (3 * ids[:, None] + np.arange(3, dtype=np.int32)).ravel()
        rows.append(np.repeat(ix, len(ix)))
        cols.append(np.tile(ix, len(ix)))
        coeff.append(local.ravel())
        if len(rows) >= 64 or h + 1 == total:
            K += sparse.coo_matrix(
                (np.concatenate(coeff), (np.concatenate(rows), np.concatenate(cols))),
                shape=K.shape,
            ).tocsr()
            rows.clear()
            cols.clear()
            coeff.clear()
    return (K + K.T) * 0.5, F, volume, condition, int(total)


def loaded(space, q, material, pressure=1.0):
    K, F, volume, condition, total = assemble(space, q, material, pressure)
    fixed = space.P[space.ids[:, -1, :].ravel()].indices
    free = np.setdiff1d(np.arange(len(F)), fixed)
    active = (3 * free[:, None] + np.arange(3)).ravel()
    U = np.zeros_like(F)
    U[free] = spsolve(K[active][:, active], F[free].ravel()).reshape(-1, 3)
    residual = (K @ U.ravel()).reshape(-1, 3) - F
    force = F.sum(0)
    balance = np.linalg.norm(residual.sum(0) + force) / np.linalg.norm(F)
    err = np.linalg.norm(residual[free]) / np.linalg.norm(F[free])
    require(max(balance, err) < 1e-8, "unbalanced solve")
    return U, dict(
        q=q,
        spans=total,
        controls=len(F),
        free=len(active),
        volume=volume,
        cond=condition,
        energy=float((U * F).sum() / 2),
        residual=err,
        balance=balance,
        force=force.tolist(),
    )
