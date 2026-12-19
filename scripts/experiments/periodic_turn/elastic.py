"""Plane stress on an uncut annulus. Outer Dirichlet by trace elimination."""

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from wall_space import leaves
import inglis
from ring import N, M, basis, chart

E, NU = 70000.0, 0.33
C = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])


def rule(q):
    p, w = np.polynomial.legendre.leggauss(q)
    return (p + 1) / 2, w / 2


def imposed(a):
    p, w = rule(16)
    u = (np.arange(N)[:, None] + p).ravel() / N
    z, du, _ = chart(a, u, 1)
    T = sp.eye(N * (M + 2), format="csr")
    B = basis((N, M), T, u, np.ones_like(u))[0][:, M + 1 :: M + 2].toarray() * 2
    np.testing.assert_allclose(B.sum(1), 1)
    W = B.T * (abs(du) * np.tile(w, N))
    return np.linalg.solve(W @ B, W @ inglis.solution(z, a, E, NU)[0])


def constraints(active, values):
    # At the outer edge (v=1), the final two coefficients enter equally.
    loc = dict((label, i) for i, label in enumerate(active))
    ends = np.array([loc[0, (i + 1) * (M + 2) - 1] for i in range(N)])
    prev = np.array([loc[0, (i + 1) * (M + 2) - 2] for i in range(N)])
    free = np.setdiff1d(np.arange(len(active)), ends)
    Q = sp.eye(len(active), format="lil")
    for i, j in zip(ends, prev):
        Q[i, j] = -1
    U = np.zeros((len(active), 2))
    U[ends] = 2 * values
    return sp.kron(sp.eye(2), Q.tocsr()[:, free], format="csr"), U.T.ravel()


def gradients(a, shape, T, u, v, left=False):
    _, du, dv = chart(a, u, v)
    # Negative for CCW followed by outward; integrate with positive area.
    J = (du.conj() * dv).imag
    if not np.all(J < 0):
        raise ValueError("fold")
    _, U, V = basis(shape, T, u, v, left)
    X = sp.diags(dv.imag / J) @ U - sp.diags(du.imag / J) @ V
    Y = sp.diags(du.real / J) @ V - sp.diags(dv.real / J) @ U
    return X, Y, -J


def stiffness(a, areas, T, q):
    p, w = rule(q)
    xy = np.stack(np.meshgrid(p, p), axis=-1).reshape(-1, 2)
    weights = np.outer(w, w).ravel()
    K = sp.csr_matrix((T.shape[1] * 2,) * 2)
    live = np.array(list(leaves(areas)))
    for start in range(0, len(live), 128):
        lev, i, j = live[start : start + 128].T
        widths = np.array([1 / N, 1 / M]) / 2.0 ** lev[:, None]
        u, v = (
            ((np.stack([i, j], axis=-1)[:, None] + xy) * widths[:, None])
            .reshape(-1, 2)
            .T
        )
        X, Y, det = gradients(a, areas[-1].shape, T, u, v)
        W = sp.diags(det * np.outer(widths.prod(1), weights).ravel())
        xx = X.T @ W @ X
        yy = Y.T @ W @ Y
        xyblock = X.T @ W @ Y
        off = C[0, 1] * xyblock + C[2, 2] * xyblock.T
        K += sp.bmat(
            [[C[0, 0] * xx + C[2, 2] * yy, off], [off.T, C[1, 1] * yy + C[2, 2] * xx]],
            format="csr",
        )
    return K


def solve(a, space, values, q):
    areas, T, active, _ = space
    K = stiffness(a, areas, T, q)
    Q, U = constraints(active, values)
    rhs = -Q.T @ (K @ U)
    U += Q @ spsolve((Q.T @ K @ Q).tocsc(), rhs)
    res = np.linalg.norm(Q.T @ (K @ U)) / np.linalg.norm(rhs)
    if not res < 1e-8 or not np.isfinite(U).all():
        raise ValueError("solve")
    return U, dict(free=Q.shape[1], residual=res, energy=float(U @ (K @ U) / 2))


def stress(a, space, U, u, left=False):
    areas, T, *_ = space
    x, y = U.reshape(2, -1)
    X, Y, _ = gradients(a, areas[-1].shape, T, u, np.zeros_like(u), left)
    return np.stack((X @ x, Y @ y, Y @ x + X @ y), axis=1) @ C
