"""Rational tensor evaluation and one-sided physical stress probes."""

import numpy as np


def product3(a, b, c):
    return np.kron(np.kron(a, b), c)


def forms(grids, face=None):
    arrays = [list(g[1:4]) for g in grids]
    if face is not None:
        fun = grids[1][4]
        arrays[1] = [fun([face]), fun([face], nu=1), np.ones(1)]
    N = product3(*(a[0] for a in arrays))
    D = np.array(
        [product3(*(a[int(j == i)] for i, a in enumerate(arrays))) for j in range(3)]
    )
    W = product3(*(a[2] for a in arrays))
    return N, D, W


def evaluate(P, N, D):
    # Exact rational tensor basis, not an interpolation of the displacement
    # on the surface. The same weights describe the geometry and the field.
    H = N @ P
    dH = D @ P
    X = H[:, :3] / H[:, 3:]
    J = ((dH[:, :, :3] - X[None] * dH[:, :, 3:]) / H[None, :, 3:]).transpose(1, 0, 2)
    A = N * P[:, 3] / H[:, 3:]
    dA = (D * P[:, 3] - A[None] * dH[:, :, 3:]) / H[None, :, 3:]
    return X, J, A, dA.transpose(1, 0, 2)


def read_chart(P, grid, u, uvw, E, nu):
    b = [g[-1](uvw[:, i]) for i, g in enumerate(grid)]
    a = [g[-1](uvw[:, i], 1) for i, g in enumerate(grid)]

    def tens(arr):
        return np.einsum("ia,ib,ic->iabc", *arr).reshape(len(uvw), -1)

    N = tens(b)
    D = np.array(
        [
            tens([aa if j == i else bb for i, (aa, bb) in enumerate(zip(a, b))])
            for j in range(3)
        ]
    )
    X, J, A, dA = evaluate(P, N, D)
    grad = np.linalg.inv(J) @ (dA @ u)
    G = E / (1 + nu)
    sig = 0.5 * G * (grad + grad.transpose(0, 2, 1)) + G * nu / (1 - 2 * nu) * np.trace(
        grad, axis1=1, axis2=2
    )[:, None, None] * np.eye(3)
    dev = sig - np.trace(sig, axis1=1, axis2=2)[:, None, None] / 3 * np.eye(3)
    vm = np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2)))
    return X, J, A @ u, sig, vm


def point(charts, u, x, E, nu):
    answers = []
    for i, (P, ids, g, tag) in enumerate(charts):
        ctrl = P[:, :3] / P[:, 3:]
        if (x < ctrl.min(0) - 1e-8).any() or (x > ctrl.max(0) + 1e-8).any():
            continue
        uvw = np.full((1, 3), 0.5)
        for k in range(25):
            X, J, U, S, V = read_chart(P, g, u[ids], uvw, E, nu)
            if np.linalg.norm(X[0] - x) < 1e-8:
                answers.append(
                    dict(
                        patch=i, tag=tag, vm=V[0], u=U[0].tolist(), sigma=S[0].tolist()
                    )
                )
                break
            nxt = np.clip(uvw + (x - X) @ np.linalg.inv(J[0]), 0, 1)
            if np.linalg.norm(nxt - uvw) < 1e-12:
                break
            uvw = nxt
    if not answers:
        raise ValueError(x)
    return dict(at=x, values=answers)
