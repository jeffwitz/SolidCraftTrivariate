"""One-sided evaluation. No extrapolation across voids or averaging."""

import numpy as np
from model import maps, gradient, shape, quad
from elasticity import stress
from thb import physical


def inverse(m, x):
    owner = np.full(len(x), -1)
    params = np.zeros_like(x)
    for i, (_, _, h) in enumerate(m.cells):
        pts = h[:, :3] / h[:, 3, None]
        lo = pts.min(0)
        hi = pts.max(0)
        idx = np.where(
            (owner < 0) & np.all((x >= lo - 1e-10) & (x <= hi + 1e-10), axis=1)
        )[0]
        if not len(idx):
            continue
        u = np.full((len(idx), 3), 0.5)
        if len(h) == 40:
            u[:, 1] = 0.25
        for _ in range(25):
            X, J, _ = maps(shape(u, len(h)), h)
            r = X - x[idx]
            if np.max(abs(r)) < 1e-10:
                break
            inc = (r[:, None, :] @ np.linalg.pinv(J))[:, 0, :]
            u = (u - inc).clip(0, 1)
            if len(h) == 40:
                u[:, 1] = np.minimum(u[:, 0], u[:, 1])
        X = maps(shape(u, len(h)), h)[0]
        ok = np.max(abs(X - x[idx]), axis=1) < 1e-8
        params[idx[ok]] = u[ok]
        owner[idx[ok]] = i
    if np.min(owner) < 0:
        raise ValueError(("missing", np.sum(owner < 0), x[owner < 0][:3]))
    return owner, params


def chart(m, i, u):
    ids, c, h = m.cells[i]
    A = shape(u, len(h))
    x, J, w = maps(A, h)
    return x, J, ids, gradient(A, J, w, c)


def face(m, i, d, high, t):
    u, v = t.T
    if len(m.cells[i][2]) == 40:
        right = i in m.right
        if right:
            u = 1 - u
        coords = np.column_stack(
            (np.ones_like(u), u, v) if not d else (u, u if high != right else u * 0, v)
        )
    else:
        coords = np.insert(t, d, float(high), axis=1)
    x, J, ids, g = chart(m, i, coords)
    if len(m.cells[i][2]) == 40 and d == 1 and high != (i in m.right):
        J[:, 0] += J[:, 1]
    tang = np.delete(J, d, axis=1)
    n = np.cross(tang[:, 0], tang[:, 1])
    n /= np.linalg.norm(n, axis=1)[:, None]
    return x, n, ids, g


def corrections(x, tips, extra):
    z = np.zeros((len(x), 3, 3))
    for tip, c in zip(tips, extra):
        k = np.max(abs(x[:, ::2] - tip), axis=1) < 6
        if np.any(k):
            mat = physical(x[k], tip)[0]
            for i in range(3):
                z[k, i] = mat[:, i::3] @ c
    return z


def profiles(m, x, u, params, extras):
    out = np.zeros((u.shape[0], len(x), 3, 3))
    owner, uv = params
    for i in np.unique(owner):
        mask = owner == i
        xx, _, ids, g = chart(m, i, uv[mask])
        assert np.max(abs(x[mask] - xx)) < 1e-8
        out[:, mask] = np.einsum("naj,sjb->snab", g, u[:, ids])
    for y, c in zip(out, extras):
        y += corrections(x, m.tips, c)
    return stress(out)


def jumps(m, u, extras):
    t, _ = quad(4, 2)
    result = []
    for row in m.ledger:
        i, j, d = (int(row[k]) for k in ("left", "right", "axis"))
        x, n, ip, g = face(m, i, d, True, t)
        y, nn, jp, h = face(m, j, d, False, t)
        assert np.min(np.abs((n * nn).sum(1))) > 1 - 1e-7
        a = np.einsum("naj,sjb->snab", g, u[:, ip])
        b = np.einsum("naj,sjb->snab", h, u[:, jp])
        for p, q, extra in zip(a, b, extras):
            p += corrections(x, m.tips, extra)
            q += corrections(y, m.tips, extra)
        jump = stress(a) - stress(b)
        values = np.stack(
            [
                np.linalg.norm(jump, axis=(2, 3)).max(1),
                np.linalg.norm(np.einsum("snab,nb->sna", jump, n), axis=2).max(1),
                np.full(len(u), np.linalg.norm(x - y, axis=1).max()),
            ],
            axis=1,
        )
        assert np.isfinite(values).all()
        result.append(values)
    return np.stack(result, axis=1)
