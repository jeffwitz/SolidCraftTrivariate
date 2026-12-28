"""First circumferential harmonic for transverse traction on the annulus."""

from fem import grid, shape, Reference, lam, mu
import scipy.sparse as sp
from cvxopt import cholmod, matrix, spmatrix
from pathlib import Path
import numpy as np
import json


def solve(h):
    X, T, top, pts, weights = grid(h, False)
    n, m = len(X), len(T)

    D = np.diag([2 * mu] * 3 + [mu] * 3)
    D[:3, :3] += lam
    N, G = shape(pts)
    K = sp.csr_matrix((3 * n, 3 * n))
    for start in range(0, m, 10000):
        t = T[start : start + 10000]
        A = np.zeros((len(t), 18, 18))
        for w, v, g in zip(weights, N, G):
            j = X[t].transpose(0, 2, 1) @ g
            det = np.linalg.det(j)
            assert det.min() > 0
            grad = g @ np.linalg.inv(j)
            dx, dz = grad.transpose(2, 0, 1)
            B = np.zeros((len(t), 6, 18))
            B[:, 0, :6] = dx
            B[:, 1, 6:12] = dz
            r = X[t, 0] @ v
            B[:, 2, 12:] = B[:, 2, :6] = v / r[:, None]
            B[:, 3, :6] = dz
            B[:, 3, 6:12] = dx
            B[:, 4, :6] = -v / r[:, None]
            B[:, 4, 12:] = dx - v / r[:, None]
            B[:, 5, 6:12] = -v / r[:, None]
            B[:, 5, 12:] = dz
            A += (np.pi * r * w * det)[:, None, None] * (B.transpose(0, 2, 1) @ D @ B)
        ids = np.column_stack([t, t + n, t + 2 * n]).astype(np.int32)
        K += sp.coo_matrix(
            (A.ravel(), (ids.repeat(18, 1).ravel(), np.tile(ids, (1, 18)).ravel())),
            shape=K.shape,
        ).tocsr()
    rhs = np.zeros(3 * n)
    for i, j, z in top:
        idx = np.array([i, j, z])
        f = abs(X[i, 0] - X[j, 0]) * np.pi * X[idx, 0] * np.array([1.0, 1.0, 4.0]) / 6
        rhs[idx] += f
        rhs[2 * n + idx] -= f
    assert abs(rhs[:n].sum() * 2 - 75 * np.pi) < 1e-8
    free = np.where(np.tile(X[:, 1], 3) > 1e-8)[0]
    y = np.zeros(3 * n)
    A = sp.tril(K[free][:, free], format="coo")
    v = matrix(rhs[free])
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), v)
    y[free] = np.asarray(v).ravel()
    residual = np.linalg.norm((K @ y - rhs)[free]) / np.linalg.norm(rhs)
    assert residual < 1e-8

    out = dict(
        energy=rhs @ y / 2,
        mode_energy=rhs @ y / 2,
        residual=residual,
        free_mode=len(free),
    )
    print(h, out, flush=True)
    Path(f"side-fem-{h}.json").write_text(json.dumps(out, indent=2))
    np.savez_compressed(f"side-fem-{h}.npz", X=X, T=T, U=y.reshape(3, -1).T)


def fields(h, points):
    r = Reference(h, "side")
    U, g = r(points, derivatives=True)
    a, b, c = U.T
    eps = np.column_stack([g[:, 0, 0], g[:, 1, 1], (a + c) / points[:, 0]])
    S = np.zeros((len(U), 3, 3))
    S[:, 0, 0], S[:, 1, 1], S[:, 2, 2] = (2 * mu * eps + lam * eps.sum(1)[:, None]).T
    S[:, 0, 1] = S[:, 1, 0] = mu * (g[:, 0, 1] + g[:, 1, 0])
    S[:, 0, 2] = S[:, 2, 0] = mu * (g[:, 2, 0] - (a + c) / points[:, 0])
    S[:, 1, 2] = S[:, 2, 1] = mu * (g[:, 2, 1] - b / points[:, 0])
    return U, S


def reconstruct(mode, it, xyz):
    a, b = (xyz[:, :2] / np.linalg.norm(xyz[:, :2], axis=1)[:, None]).T
    U = mode[0][it] * np.column_stack([a, a, b])
    S = mode[1][it] * a[:, None, None]
    S[:, 2, :2] = S[:, :2, 2] = mode[1][it, 2, :2] * b[:, None]
    return U, S


if __name__ == "__main__":
    for h in (0.05, 0.025, 0.0125):
        solve(h)
