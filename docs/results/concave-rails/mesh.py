"""Analysis-only subvolumes on full-multiplicity Bezier spans. Slot study."""

import numpy as np, hashlib, math
from pathlib import Path
from itertools import product
from functools import lru_cache


def spans(body):
    for p in body["parents"]:
        d = p["degrees"]
        g = np.array(p["controls"], object).reshape(*p["shape"], 4)
        for start in product(*(range(0, n - 1, k) for k, n in zip(d, p["shape"]))):
            yield (
                p["id"],
                start,
                g[tuple(slice(i, i + k + 1) for i, k in zip(start, d))],
            )


def restrict(d, interval):
    # De Casteljau blossom at d-i copies of a and i copies of b.
    a, b = interval
    rows = []
    for i in range(d + 1):
        r = np.eye(d + 1, dtype=object)
        for t in [a] * (d - i) + [b] * i:
            r = (1 - t) * r[:-1] + t * r[1:]
        rows.append(r[0])
    return np.array(rows, object)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bern(x, n):
    return np.column_stack(
        [math.comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1)]
    )


@lru_cache(None)
def rule(shape, q, face=None, corner=False):
    g, w = np.polynomial.legendre.leggauss(q)
    g = (g + 1) / 2
    w = w / 2
    axes = [g] * 3
    weights = [w] * 3
    if face:
        axes[face[0]] = np.array([face[1]], float)
        weights[face[0]] = np.ones(1)
    u, v, t = [x.ravel() for x in np.meshgrid(*axes, indexing="ij")]
    wt = np.kron(np.kron(*weights[:2]), weights[2])
    if corner and not face:
        wt = np.tile(wt * v, 2)
        u = np.tile(u, 2)
        v, t = 1 - np.r_[v, v * t], 1 - np.r_[v * t, v]
    L = []
    D = []
    for x, n in zip([u, v, t], shape):
        L.append(bern(x, n - 1))
        r = bern(x, n - 2)
        D.append((n - 1) * (np.pad(r, ((0, 0), (1, 0))) - np.pad(r, ((0, 0), (0, 1)))))

    def tensor(f):
        return np.einsum("ni,nj,nk->nijk", *f).reshape(len(u), -1)

    return (
        wt,
        tensor(L),
        np.stack([tensor(L[:j] + [D[j]] + L[j + 1 :]) for j in range(3)], axis=2),
    )


def quadrature(H, q, face=None, corner=False):
    W, B, D = rule(H.shape[:-1], q, face, corner)
    h = H.reshape(-1, 4).astype(float)
    x = h[:, :3] / h[:, 3:]
    b = B * h[:, 3]
    w = b.sum(1)
    N = b / w[:, None]
    d = D * h[None, :, 3, None]
    G = (d - N[:, :, None] * d.sum(1)[:, None, :]) / w[:, None, None]
    J = x.T @ G
    if face:
        a, t = face
        ds = np.cross(J[:, :, (a + 1) % 3], J[:, :, (a + 2) % 3]) * (2 * t - 1)
        return N, ds * W[:, None]
    det = np.linalg.det(J)
    assert det.min() > 0
    return G @ np.linalg.inv(J), W * det
