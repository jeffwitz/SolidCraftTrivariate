"""Manufactured field and point evaluator from the supplied slot review."""

from mesh import bern
import numpy as np

E = 210000.0
nu = 0.3
mu = E / 2 / (1 + nu)
lam = E * nu / (1 + nu) / (1 - 2 * nu)


def u_(X):
    x, y, z = X
    return 1e-4 * np.array(
        [
            z * np.sin(x / 25 + 0.3) * np.cos(y / 30),
            z * np.cos(x / 22) * np.sin(y / 25 + 0.4) + z * z / 20,
            z * np.sin(x / 28 + y / 33 + z / 15),
        ]
    )


def sig(g):
    return mu * (g + g.transpose(0, 2, 1)) + lam * np.trace(g, axis1=1, axis2=2)[
        :, None, None
    ] * np.eye(3)


def exact(X):
    g = np.zeros((len(X), 3, 3))
    for j in range(3):
        Z = X.T.astype(complex).copy()
        Z[j] += 1e-20j
        g[:, :, j] = u_(Z).imag.T / 1e-20
    return sig(g)


def local(H, u, v, t):
    """Rational basis and parameter gradients at arbitrary points, the singular line included."""
    s = H.shape[:-1]
    L = []
    D = []
    for x, n in zip((u, v, t), s):
        L.append(bern(x, n - 1))
        r = bern(x, n - 2)
        D.append((n - 1) * (np.pad(r, ((0, 0), (1, 0))) - np.pad(r, ((0, 0), (0, 1)))))
    T = lambda f: np.einsum("ni,nj,nk->nijk", *f).reshape(len(u), -1)
    h = H.reshape(-1, 4).astype(float)
    B = T(L) * h[:, 3]
    d = (
        np.stack([T(L[:j] + [D[j]] + L[j + 1 :]) for j in range(3)], 2)
        * h[None, :, 3, None]
    )
    w = B.sum(1)
    N = B / w[:, None]
    return N, (d - N[:, :, None] * d.sum(1)[:, None, :]) / w[:, None, None]
