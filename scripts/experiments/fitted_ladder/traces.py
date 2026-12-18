"""One-sided stresses on the original contacts and the added sub-span interfaces."""

import numpy as np
from space import GRADED
from model import maps, shape, gradient, quad
from elasticity import stress


def evaluate(cell, u, disp):
    ids, c, h = cell
    B = shape(u, len(h))
    x, J, w = maps(B, h)
    g = gradient(B, J, w, c)
    return x, J, stress(g @ disp[ids]), (B[:, 0] @ c) @ disp[ids] / w[:, 0, None]


def partition(u, n):
    if n == 6:
        t = np.array([0, *GRADED, 1])
        k = np.searchsorted(t[1:-1], u, side="right")
        return k, (u - t[k]) / (t[k + 1] - t[k])
    return np.minimum((u * n).astype(int), n - 1), u * n - np.minimum(
        (u * n).astype(int), n - 1
    )


def locate(parts, u):
    dims = np.max(list(parts), axis=0) + 1
    if len(dims) == 3:
        if 6 in dims:
            result = [partition(r, n) for r, n in zip(u.T, dims)]
            return tuple(np.stack(s, axis=1) for s in zip(*result))
        v = u * dims
        key = np.minimum(v.astype(int), dims - 1)
        return key, v - key
    v = u.copy()
    key = np.zeros((len(v), 2), int)
    if dims[0] == 4:
        x, y = (2 * u[:, :2]).T
        idx = np.select([x <= 1, y >= 1, x - y >= 1], [0, 2, 1], 3)
        key[:, 0] = idx
        v[:, :2] = (
            np.column_stack((x, y)) - np.array([[0, 0], [1, 0], [1, 1], [2, 1]])[idx]
        )
        v[idx == 3, :2] *= -1
    key[:, 1], v[:, 2] = partition(u[:, 2], dims[1])
    return key, v


def at(parts, t, disp):
    key, u = locate(parts, t)
    assert u.min() >= -1e-10 and u.max() <= 1 + 1e-10
    x = np.empty_like(t)
    S = np.empty((len(x), 3, 3))
    v = x.copy()
    done = np.zeros(len(t), bool)
    for idx, cell in parts.items():
        ok = np.all(key == idx, axis=1)
        if ok.any():
            x[ok], _, S[ok], v[ok] = evaluate(cell, u[ok], disp)
            done |= ok
    assert done.all()
    return x, S, v


def face_coords(m, i, k, high, t):
    if len(m.cells[i][2]) == 64:
        return np.insert(t, k, float(high), axis=1), False
    right = i in m.right
    u, v = t.T
    if right:
        u = 1 - u
    if k == 0:
        return np.column_stack((np.ones_like(u), u, v)), False
    slant = right != high
    return np.column_stack((u, u if slant else u * 0, v)), slant


def measure(a, b, J, k, slant, w):
    if slant:
        J[:, 0] += J[:, 1]
    p, q = np.delete(J, k, axis=1).transpose(1, 0, 2)
    cross = np.cross(p, q)
    area = np.linalg.norm(cross, axis=1)
    n = cross / area[:, None]
    diff = a[1] - b[1]
    tr = np.linalg.norm((diff @ n[..., None])[:, :, 0], axis=1)
    s = np.linalg.norm(diff, axis=(1, 2))
    return [
        s.max(),
        tr.max(),
        abs(a[0] - b[0]).max(),
        abs(a[2] - b[2]).max(),
        (w * area).sum(),
        w @ (area * s * s),
        w @ (area * tr * tr),
    ]


def internal(parts, disp, t, w):
    for key, cell in parts.items():
        for axis in range(len(key)):
            adj = list(key)
            adj[axis] += 1
            adj = tuple(adj)
            prism = len(key) == 2
            if adj not in parts or (prism and axis == 0):
                continue
            k = 2 if prism else axis
            uv = t.copy()
            ww = w
            if prism:
                uv[:, 1] *= uv[:, 0]
                ww = w * uv[:, 0]
            a, J, s, v = evaluate(cell, np.insert(uv, k, 1.0, axis=1), disp)
            b, _, r, h = evaluate(parts[adj], np.insert(uv, k, 0.0, axis=1), disp)
            yield measure((a, s, v), (b, r, h), J, k, False, ww)
        if len(key) == 2 and key[0] == 3:
            for i in range(3):

                def tri(r):
                    return np.column_stack(
                        (
                            (r if i else np.ones_like(r)),
                            (r if i != 2 else 0 * r),
                            t[:, 1],
                        )
                    )

                a, J, s, v = evaluate(cell, tri(t[:, 0]), disp)
                b, _, r, h = evaluate(parts[i, key[1]], tri(1 - t[:, 0]), disp)
                yield measure((a, s, v), (b, r, h), J, int(i > 0), i == 1, w)


def jumps(m, charts, disp):
    t, w = quad(4, 2)
    original = []
    inside = []
    for i, j, k in m.faces:
        u, slant = face_coords(m, i, k, True, t)
        v, _ = face_coords(m, j, k, False, t)
        h = m.cells[i][2]
        _, J, _ = maps(shape(u, len(h)), h)
        original.append(
            measure(at(charts[i], u, disp), at(charts[j], v, disp), J, k, slant, w)
        )
    for chart in charts:
        inside.extend(internal(chart, disp, t, w))
    return np.array(original), np.array(inside)


def summary(data):
    assert np.isfinite(data).all()
    return dict(
        count=len(data),
        maxima=data[:, :4].max(0).tolist(),
        rms=np.sqrt(data[:, 5:].sum(0) / data[:, 4].sum()).tolist(),
        worst=int(data[:, 0].argmax()),
    )
