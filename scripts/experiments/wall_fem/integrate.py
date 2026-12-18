"""Split the chart integration at transverse THB knots."""

import numpy as np
import scipy.sparse as sp
from model import shape, maps, gradient, Model, OUT
from elasticity import vec, flatten
from thb import physical, U, N
from functools import lru_cache


@lru_cache(None)
def gauss(q):
    t, w = np.polynomial.legendre.leggauss(q)
    return (t + 1) / 2, w / 2


def split(cp, knots, q):
    a = cp[:, 0, 0] / cp[:, 0, 1]
    d = cp[:, -1, 0] / cp[:, -1, 1]
    x = np.clip(knots[None, :], np.minimum(a, d)[:, None], np.maximum(a, d)[:, None])
    x = np.where((a < d)[:, None], x, x[:, ::-1])
    p = (x - a[:, None]) / (d - a)[:, None]
    assert np.isfinite(p).all()
    low = p <= 0
    high = p >= 1
    aa, b, c, dd = (cp[:, :, 0, None] - cp[:, :, 1, None] * x[:, None, :]).transpose(
        1, 0, 2
    )
    v = 3 * (b - aa)
    w = 3 * (aa - 2 * b + c)
    g = dd - aa - v - w
    left = np.zeros_like(p)
    right = left + 1
    for _ in range(50):
        p = (left + right) * 0.5
        h = ((g * p + w) * p + v) * p + aa
        mask = (h > 0) == ((d - a)[:, None] > 0)
        right = np.where(mask, p, right)
        left = np.where(mask, left, p)
    assert abs(h).max() < 1e-8
    p[low] = 0
    p[high] = 1
    delta = np.diff(p, axis=1)
    i, j = np.where(delta > 0)
    t, m = gauss(q)
    return (
        np.repeat(i, q),
        (p[i, j, None] + delta[i, j, None] * t).ravel(),
        (delta[i, j, None] * m).ravel(),
    )


def sample(h, tip, q, r):
    # Cubic x(s,t) independent of height and z(s,v,t) cubic in height;
    # prism height v=s*a; depth t. Verify this subcase before inversion.
    t, b = gauss(r)
    knots = np.arange(4) / 3
    u = np.array(
        [[s, a * s if len(h) == 40 else a, z] for z in t for s in knots for a in knots]
    )
    xx = (shape(u, len(h))[:, 0] @ h[:, [0, 3]]).reshape(-1, 4, 4, 2)
    x = xx[:, :, :, 0] / xx[:, :, :, 1]
    assert np.ptp(x, axis=2).max() < 1e-10
    C = np.array(
        [[1, 0, 0, 0], [-5 / 6, 3, -1.5, 1 / 3], [1 / 3, -1.5, 3, -5 / 6], [0, 0, 0, 1]]
    )
    i, s, w = split(C @ xx[:, :, 0, :], U + tip[0], q)
    if not len(s):
        return
    g = s if len(h) == 40 else np.ones_like(s)
    u = np.column_stack((s.repeat(4), (g[:, None] * knots).ravel(), t[i].repeat(4)))
    cp = C @ (shape(u, len(h))[:, 0] @ h[:, [2, 3]]).reshape(-1, 4, 2)
    k, a, v = split(cp, U + tip[1], q)
    return np.column_stack((s[k], g[k] * a, t[i[k]])), (b[i] * w * g)[k] * v


def integrate(m, q):
    r = 9 if q == 3 else 13
    for side, tip in enumerate(m.tips):
        cross = sp.csr_matrix((3 * m.size, 3 * N))
        K = sp.csr_matrix((3 * N, 3 * N))
        mass = np.zeros(N)
        count = 0
        for i, (idx, c, h) in enumerate(m.cells):
            a = h[:, ::2] / h[:, 3, None] - tip
            if np.any(a.min(0) >= 6) or np.any(a.max(0) <= -6):
                continue
            pair = sample(h, tip, q, r)
            if pair is None:
                continue
            u, b = pair
            count += len(b)
            C = np.zeros((3 * len(idx), 3 * N))
            for k in range(0, len(b), 3000):
                B = shape(u[k : k + 3000], len(h))
                x, J, w = maps(B, h)
                G = flatten(gradient(B, J, w, c))
                T, ids, V = physical(x, tip)
                weight = np.linalg.det(J) * b[k : k + 3000]
                assert weight.min() > 0
                mass += np.bincount(
                    ids.ravel(), (weight[:, None] * V).ravel(), minlength=N
                )
                Tt = T.multiply(weight[:, None]).tocsr().T.tocsr()
                C += (Tt @ G).T
                K += Tt @ T
            S = sp.coo_matrix(C)
            cross += sp.csr_matrix(
                (S.data, (vec(idx)[S.row], S.col)), shape=cross.shape
            )
            if len(b) > 1000:
                print(r, side, i, count, flush=True)
        name = OUT / f"local{r}-{side}"
        sp.save_npz(str(name) + "K.npz", K)
        sp.save_npz(str(name) + "C.npz", cross)
        np.save(str(name) + "m.npy", mass)
        print("assembled", side, count, flush=True)


if __name__ == "__main__":
    import sys

    integrate(Model(), int(sys.argv[1]))
