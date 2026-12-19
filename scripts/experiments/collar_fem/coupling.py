"""One-sided face quadrature for displacement penalty and independent traces."""

from collections import defaultdict
import numpy as np
import scipy.sparse as sp
from model import quad, maps, shape
from cubic_maps import basis
from geometry import radial
from traces import evaluate, measure, summary


def plane(c, u):
    a, b = basis(u[:, 0])
    d, e = basis(u[:, 1])
    v = (a @ c.reshape(4, 8)).reshape(-1, 4, 2)

    def dot(p, q):
        return (p[:, :, None] * q).sum(1)

    return dot(d, v), dot(d, (b @ c.reshape(4, 8)).reshape(-1, 4, 2)), dot(e, v)


def locate(f, x):
    # Invert the two-dimensional section; the depth is affine.
    p = x[:, ::2]
    own = np.full(len(x), -1)
    uv = np.zeros((len(x), 3))
    for i, strip in enumerate(f.s.strips):
        for layer in (0, 1):
            c = np.array([radial(row, layer) for row in strip], float)
            ids = np.flatnonzero(
                (own < 0)
                & np.all(
                    (p >= c.min((0, 1)) - 1e-10) & (p <= c.max((0, 1)) + 1e-10), axis=1
                )
            )
            if not len(ids):
                continue
            u = np.full((len(ids), 2), 0.5)
            for _ in range(20):
                y, a, b = plane(c, u)
                dx, dy = (p[ids] - y).T
                det = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
                assert np.all(det > 0)
                step = (
                    np.column_stack(
                        [dx * b[:, 1] - dy * b[:, 0], dy * a[:, 0] - dx * a[:, 1]]
                    )
                    / det[:, None]
                )
                new = (u + step).clip(0, 1)
                if abs(new - u).max() < 1e-13:
                    break
                u = new
            ok = abs(plane(c, u)[0] - p[ids]).max(1) < 1e-9
            own[ids[ok]] = i
            uv[ids[ok], 0] = u[ok, 0]
            uv[ids[ok], 1] = (layer + u[ok, 1]) / 2
    assert own.min() >= 0, ("missing", sum(own < 0), p[own < 0][:3])
    a, b = map(float, f.depth)
    uv[:, 2] = (-x[:, 1] - a) / (b - a)
    keys = [own]
    for k, t in enumerate([f.rk, f.dk], 1):
        assert uv[:, k].min() >= -1e-10 and uv[:, k].max() <= 1 + 1e-10
        j = np.searchsorted(t[1:-1], uv[:, k])
        keys.append(j)
        uv[:, k] = ((uv[:, k] - t[j]) / (t[j + 1] - t[j])).clip(0, 1)
    groups = defaultdict(list)
    for i, key in enumerate(zip(*keys)):
        groups[key].append(i)
    return groups, uv


def samples(ties, charts, q):
    t, w = quad(q, 2)
    for i, k, high in ties:
        for key, cell in charts[i].items():
            if key[k] != high * max(a[k] for a in charts[i]):
                continue
            u = np.insert(t, k, float(high), axis=1)
            x, J, _ = maps(shape(u, 64), cell[2])
            a, b = np.delete(J, k, axis=1).transpose(1, 0, 2)
            area = w * np.linalg.norm(np.cross(a, b), axis=1)
            yield k, cell, u, x, area


def paired(ties, charts, f, q):
    data = list(samples(ties, charts, q))
    x = np.vstack([d[3] for d in data])
    groups, uv = locate(f, x)
    matches = defaultdict(list)
    for key, ids in groups.items():
        for j in ids:
            matches[j // (q * q), key].append(j % (q * q))
    for (j, key), idx in matches.items():
        k, cell, u, xx, w = data[j]
        v = uv[j * q * q + np.array(idx)]
        yield k, cell, u[idx], f.parts[key], v, w[idx]


def values(cell, u):
    ids, c, h = cell
    B = shape(u, 64)
    x, _, w = maps(B, h)
    y = (B[:, 0] @ c) / w[:, 0, None]
    ok = y.any(0)
    return x, ids[ok], y[:, ok]


def penalty(ties, charts, f, n, q):
    rows = []
    cols = []
    vals = []
    area = defaultdict(float)
    worst = 0
    for k, a, u, b, v, w in paired(ties, charts, f, q):
        x, i, p = values(a, u)
        y, j, r = values(b, v)
        worst = max(worst, abs(x - y).max())
        area[k] += w.sum()
        idx = np.r_[i, n + j]
        z = np.c_[p, -r]
        assert np.max(abs(z.sum(1))) < 1e-12
        rows.append(np.repeat(idx, len(idx)))
        cols.append(np.tile(idx, len(idx)))
        vals.append((z.T @ (w[:, None] * z)).ravel())
    assert worst < 1e-7
    size = n + len(f.nodes)
    m = sp.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(size, size),
    ).tocsr()
    return sp.kron(m, sp.eye(3), format="csr"), worst, list(area.values())


def check(ties, charts, f, ua, ub):
    data = defaultdict(list)
    for k, a, u, b, v, w in paired(ties, charts, f, 4):
        x, J, s, d = evaluate(a, u, ua)
        y, _, t, e = evaluate(b, v, ub)
        j, h = np.delete(J, k, axis=1).transpose(1, 0, 2)
        data["rear" if k == 2 else "cap"].append(
            measure(
                (x, s, d),
                (y, t, e),
                J,
                k,
                False,
                w / np.linalg.norm(np.cross(j, h), axis=1),
            )
        )
    out = {}
    for key, arr in data.items():
        out[key] = summary(np.array(arr))
        out[key]["face_fragments"] = out[key].pop("count")
    return out
