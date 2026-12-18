"""Full 3D isotropic elasticity with exact trace elimination on the base."""

from functools import lru_cache
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import qr
from model import quad, shape, maps, gradient, OUT

E, NU = 70000.0, 0.33
MU = E / (2 * (1 + NU))
LAM = 2 * MU * NU / (1 - 2 * NU)


def stress(D):
    return MU * (D + D.swapaxes(-1, -2)) + LAM * np.trace(D, axis1=-2, axis2=-1)[
        ..., None, None
    ] * np.eye(3)


def vm(s):
    tr = np.trace(s, axis1=-2, axis2=-1)
    return np.sqrt(
        1.5 * np.sum((s - tr[..., None, None] / 3 * np.eye(3)) ** 2, axis=(-1, -2))
    )


def elastic(a):
    # Gram of scalar physical derivatives in site-major order
    b = a.reshape(a.shape[0] // 3, 3, -1, 3)
    k = LAM * b + MU * b.swapaxes(1, 3)
    h = MU * np.trace(b, axis1=1, axis2=3)
    for i in range(3):
        k[:, i, :, i] += h
    return k.reshape(a.shape)


def flatten(g):
    return np.ascontiguousarray(g.swapaxes(1, 2).reshape(len(g), -1))


def vec(ids):
    return (ids[:, None] * 3 + np.arange(3)).ravel()


@lru_cache(None)
def rule(n, q):
    u, w = quad(q, 3)
    if n == 40:
        u[:, 1] *= u[:, 0]
        w *= u[:, 0]
    return shape(u, n), w


def assemble(m, q):
    values = []
    ids = []
    b = []
    load = np.zeros((m.size, 3))
    volume = 0.0
    uv, sw = quad(16, 2)
    for idx, c, h in m.cells:
        B, W = rule(len(h), q)
        x, J, w = maps(B, h)
        det = np.linalg.det(J)
        assert det.min() > 0
        r = W * det
        volume += sum(r)
        G = flatten(gradient(B, J, w, c))
        values.append(elastic(G.T @ (G * r[:, None])))
        ids.append(vec(idx))
        z = h[:, 2] / h[:, 3]
        if z.min() == 0:
            b.extend(idx[c[z == 0].sum(0) > 0])
        if len(h) == 64:
            for d in range(3):
                for side in [0, 1]:
                    if not np.all(
                        abs(np.take(z.reshape(4, 4, 4), 3 * side, axis=d) - 50) < 1e-10
                    ):
                        continue
                    A = shape(np.insert(uv, d, side, axis=1), 64)
                    x, J, w = maps(A, h)
                    u, v = np.delete(J, d, axis=1).transpose(1, 0, 2)
                    area = np.linalg.norm(np.cross(u, v), axis=1)
                    load[idx, 2] -= (sw * area / w[:, 0]) @ (A[:, 0] @ c)
    print("volume", volume, "area", -load.sum(), flush=True)
    a = np.concatenate([v.ravel() for v in values])
    del values
    i = np.concatenate([np.repeat(t.astype("i"), len(t)) for t in ids])
    j = np.concatenate([np.tile(t.astype("i"), len(t)) for t in ids])
    K = sp.coo_matrix((a, (i, j)), shape=(m.size * 3,) * 2).tocsr()
    sp.save_npz(OUT / f"K{q}.npz", K, compressed=False)
    np.savez(OUT / f"f{q}.npz", f=load.ravel(), b=np.unique(b), volume=volume)


def lift(model, b, raw):
    n = model.size
    if raw:
        return sp.eye(n, format="csr")[:, np.setdiff1d(np.arange(n), b)]
    # Remove identity rows and solve the remaining small boundary system
    P = model.P[:, ~np.isin(model.free, b)]
    S = P[b]
    j = np.unique(S.indices)
    U = S[:, j].toarray()
    Q, R, k = qr(U, pivoting=True)
    r = np.linalg.matrix_rank(U)
    free = np.setdiff1d(np.arange(P.shape[1]), j[k[:r]])
    V = sp.eye(P.shape[1], format="lil")[:, free]
    if r:
        V[np.ix_(j[k[:r]], np.searchsorted(free, j[k[r:]]))] = -np.linalg.solve(
            R[:r, :r], R[:r, r:]
        )
    L = (P @ V.tocsr()).tocsr()
    assert abs(L[b]).max() < 1e-12
    return L


def solve(model, q, name, extra=None):
    K = sp.load_npz(OUT / f"K{q}.npz")
    D = np.load(OUT / f"f{q}.npz")
    b = D["b"]
    f = D["f"]
    P = sp.kron(lift(model, b, name == "raw"), sp.eye(3), format="csr")
    n = P.shape[1]
    A = P.T @ K @ P
    g = P.T @ f
    if extra is not None:
        C, T = extra
        B = P.T @ C
        A = sp.bmat([[A, B], [B.T, T]], format="csr")
        g = np.r_[g, np.zeros(T.shape[0])]
    A = ((A + A.T) * 0.5).tocsc()
    A.eliminate_zeros()
    scale = sp.diags(1 / np.sqrt(A.diagonal()))
    print(name, "free", A.shape[0], "nnz", A.nnz, flush=True)
    lu = sla.splu(
        (scale @ A @ scale).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0
    )
    assert lu.U.diagonal().min() > 0

    def apply(b):
        return scale @ lu.solve(scale @ b)

    v = apply(g)
    for _ in range(2):
        v += apply(g - A @ v)
    U = P @ v[:n]
    r = K @ U - f
    if extra is not None:
        r += C @ v[n:]
    reaction = (
        r.reshape(-1, 3)[b].sum(0)
        if name == "raw"
        else (model.P.T @ r.reshape(-1, 3))[np.unique(model.P[b].indices)].sum(0)
    )
    residual = np.linalg.norm(A @ v - g) / np.linalg.norm(g)
    # The base may have dependent equations; use a virtual rigid translation
    # in the pre-clamp field to recover total work-conjugate reactions.
    assert np.linalg.norm(reaction + f.reshape(-1, 3).sum(0)) / abs(f.sum()) < 1e-8
    imbalance = np.linalg.norm((r + f).reshape(-1, 3).sum(0)) / abs(f.sum())
    energy = 0.5 * v @ g
    print(
        "energy",
        energy,
        "residual",
        residual,
        "imbalance",
        imbalance,
        "base",
        reaction,
        flush=True,
    )
    np.savez(
        OUT / f"{name}{q}.npz",
        u=U.reshape(-1, 3),
        v=v[n:].reshape(-1, 3),
        energy=energy,
        residual=residual,
        imbalance=imbalance,
        free=len(v),
    )
