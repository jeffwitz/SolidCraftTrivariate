"""Independent harmonic T6 section. The 3D solution is constructed by superposition."""

from fem import grid, shape, Reference, lam, mu
import scipy.sparse as sp
from cvxopt import cholmod, matrix, spmatrix
from pathlib import Path
import numpy as np, json

k = np.pi / 10


def solve(h):
    X, T, top, pts, weights = grid(h, False)
    n, m = len(X), len(T)
    baseline = np.load(f"step-fem-{h}.npz")
    assert np.array_equal(T, baseline["T"]) and np.array_equal(X, baseline["X"])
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
            B[:, 2, 12:] = k * v
            B[:, 3, :6] = dz
            B[:, 3, 6:12] = dx
            B[:, 4, :6] = -k * v
            B[:, 4, 12:] = dx
            B[:, 5, 6:12] = -k * v
            B[:, 5, 12:] = dz
            A += (5 * w * det)[:, None, None] * (B.transpose(0, 2, 1) @ D @ B)
        ids = np.column_stack([t, t + n, t + 2 * n]).astype(np.int32)
        K += sp.coo_matrix(
            (A.ravel(), (ids.repeat(18, 1).ravel(), np.tile(ids, (1, 18)).ravel())),
            shape=K.shape,
        ).tocsr()
    rhs = np.zeros(3 * n)
    for i, j, z in top:
        rhs[n + np.array([i, j, z])] -= (
            abs(X[i, 0] - X[j, 0]) * np.array([1.0, 1.0, 4.0]) / 6
        )
    assert abs(rhs.sum() + 5) < 1e-8
    free = np.where(np.tile(X[:, 1], 3) > 1e-8)[0]
    y = np.zeros(3 * n)
    A = sp.tril(K[free][:, free], format="coo")
    v = matrix(rhs[free])
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), v)
    y[free] = np.asarray(v).ravel()
    residual = np.linalg.norm((K @ y - rhs)[free]) / np.linalg.norm(rhs)
    assert residual < 1e-8
    mean = json.loads(Path(f"step-fem-{h}.json").read_text())
    out = dict(
        energy=mean["energy"] + rhs @ y / 2,
        mode_energy=rhs @ y / 2,
        residual=residual,
        free_mode=len(free),
    )
    print(h, out, flush=True)
    Path(f"vary-fem-{h}.json").write_text(json.dumps(out, indent=2))
    np.savez_compressed(f"vary-fem-{h}.npz", U=y.reshape(3, -1).T)


def fields(h, points):
    r = Reference(h, "step")
    r.U = np.load(f"vary-fem-{h}.npz")["U"]
    U, g = r(points, derivatives=True)
    a, b, c = U.T
    eps = np.column_stack([g[:, 0, 0], g[:, 1, 1], k * c])
    S = np.zeros((len(U), 3, 3))
    S[:, 0, 0], S[:, 1, 1], S[:, 2, 2] = (2 * mu * eps + lam * eps.sum(1)[:, None]).T
    S[:, 0, 1] = S[:, 1, 0] = mu * (g[:, 0, 1] + g[:, 1, 0])
    S[:, 0, 2] = S[:, 2, 0] = mu * (g[:, 2, 0] - k * a)
    S[:, 1, 2] = S[:, 2, 1] = mu * (g[:, 2, 1] - k * b)
    return U, S


def reconstruct(mean, mode, it, y):
    a = np.cos(k * y)
    b = np.sin(k * y)
    U = mean[0][it] + mode[0][it] * np.column_stack([a, a, b])
    S = mean[1][it] + mode[1][it] * a[:, None, None]
    S[:, 2, :2] = S[:, :2, 2] = mode[1][it, 2, :2] * b[:, None]
    return U, S


if __name__ == "__main__":
    for h in (0.05, 0.025, 0.0125):
        solve(h)
