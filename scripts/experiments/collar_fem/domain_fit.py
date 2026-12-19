"""Frozen bridge strip replacement, exact wall controls, chart-local analysis."""

from fractions import Fraction as F
from math import lcm
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import BSpline
import space
from fan import audit
import geometry as geo


def bridge():
    m = space.Mesh("bridge")
    _, _, _, (pts, rows, _), _ = audit.read(space.ROOT / space.INPUT["bridge"][0])
    nets = {
        i: [
            tuple(sum(pts[j][k] * v for j, v in r.items()) for k in range(4))
            for r in rs
        ]
        for i, rs in rows.items()
    }
    # The upper fillet starts at the constant bottom trace of the cap cells.
    stock = [tuple(n[j] / n[3] for j in range(3)) for h in nets.values() for n in h]
    left, front, bottom = map(min, zip(*stock))
    right, _, top = map(max, zip(*stock))
    cap = min(
        p[2] / p[3]
        for i, h in nets.items()
        if any(t for _, _, t in m.caps[i])
        for p in h
    )
    rm = {
        i
        for i, h in nets.items()
        if any(p[1] == front * p[3] for p in h) and all(p[2] <= cap * p[3] for p in h)
    }
    assert bottom < cap < top and rm
    back = max(p[1] / p[3] for i in rm for p in nets[i])
    curves = [[], []]
    for i in sorted(rm):
        h = nets[i]
        assert len(h) == 64
        for k, p in enumerate(h):
            q = h[k - k % 4]
            assert (p[0], p[2], p[3]) == (q[0], q[2], q[3])
            assert p[1] == p[3] * (back + (front - back) * F(k % 4, 3))
        for high in (0, 1):
            if (i, 1, high) not in m.exposed:
                continue
            v = h[12 * high :: 16]
            if all(p[2] == (cap if high else bottom) * p[3] for p in v):
                continue
            assert all(p[3] == 1 for p in v)
            den = lcm(*(x.denominator for p in v for x in p))
            c = [(int(p[0] * den), int(p[2] * den), den) for p in v]
            curves[high].append(
                dict(
                    id=i,
                    degree=3,
                    knots=[0] * 4 + [1] * 4,
                    controls=c[::-1] if high else c,
                )
            )
    loop = curves[0] + curves[1][::-1]
    s = geo.build(loop, ((left, right), (bottom, cap)), 0)
    ties = []
    for i, j, d in m.faces:
        if (i in rm) == (j in rm):
            continue
        assert (d == 2 and j in rm) or (d == 1 and i in rm)
        ties.append((j if d == 1 else i, d, int(d == 2)))
    return m, rm, ties, s, (-back, -front)


def metric(a, b):
    u = geo.subtract(a[-1], a[-2])
    v = geo.subtract(b[1], b[0])
    assert a[-1] == b[0]
    j = int(abs(u[1]) > abs(u[0]))
    if u[j] * v[j] <= 0 or u[0] * v[1] != u[1] * v[0]:
        return None
    return u[j] / (u[j] + v[j])


def compatible(s):
    # On a speed change flatten only the direction field's tangent. Keep
    # the wall unchanged and the rectangle handles independent.
    strips = [[list(r) for r in strip] for strip in s.strips]
    joins = []
    for i, b in enumerate(strips):
        a = strips[i - 1]
        t = metric([p[0] for p in a], [p[0] for p in b])
        rim = metric([p[-1] for p in a], [p[-1] for p in b])
        joins.append((t, rim))
        if t and t != F(1, 2):
            for handle in (a[-2], b[1]):
                delta = geo.subtract(handle[0], b[0][0])
                for r in range(1, 4):
                    handle[r] = tuple(x + y for x, y in zip(b[0][r], delta))
        for r, v in enumerate([t] * 4 + [rim]):
            if v:
                assert geo.mix(a[-2][r], b[1][r], v) == b[0][r]
    final = geo.Section(
        s.spans, tuple(tuple(tuple(r) for r in strip) for strip in strips), s.box
    )
    for i in range(len(joins)):
        for layer in (0, 1):
            assert not geo.zeros(geo.net(final, i, layer, (0, 1)))
    return final, joins


def refine(original, extra):
    knots = [0.0] * 4 + original + [1.0] * 4
    b = BSpline(knots, np.eye(len(knots) - 4), 3)
    for t in extra:
        b = b.insert_knot(t)
    e = BSpline(b.t, np.eye(len(b.c)), 3)
    for t in sorted(original + extra):
        e = e.insert_knot(t, 2)
    return b.c, [e.c[j : j + 4] for j in range(0, len(e.c) - 1, 3)], np.unique(b.t)


def angular(i, j, r, k, joins, pr):
    if j in (1, 2):
        return {(i, j, r, k): 1.0}
    s = (i + int(j == 3)) % len(joins)
    wall, rim = joins[s]
    # Knot insertion mixes the two tangential metrics. A mixed pole
    # cannot inherit one of two unequal speeds without changing shape.
    t = wall if not pr[r, -1] else rim if pr[r, -1] == 1 or wall == rim else None
    if t is None:
        return {(s, 0, r, k): 1.0}
    return {((s - 1) % len(joins), 2, r, k): float(1 - t), (s, 1, r, k): float(t)}


def collar(s, joins, depth, fine):
    pr, er, rk = refine([0.5], [0.25, 0.625, 0.75, 0.875] if fine else [])
    pd, ed, dk = refine([], [0.25, 0.5, 0.75] if fine else [])
    xy = pr @ np.array(s.strips, float)
    y = -pd @ np.linspace(*map(float, depth), 4)
    poles = {}
    cells = {}
    bottom = float(s.box[1][0])
    clamp = []
    for i, a, b in np.ndindex(len(joins), len(er), len(ed)):
        mat = {}
        for j, r, k in np.ndindex(4, len(pr), len(pd)):
            if not er[a][:, r].any() or not ed[b][:, k].any():
                continue
            block = np.outer(er[a][:, r], ed[b][:, k])
            for key, w in angular(i, j, r, k, joins, pr).items():
                idx = poles.setdefault(key, len(poles))
                mat.setdefault(idx, np.zeros((4, 4, 4)))[j] += w * block
        idx = np.array(list(mat))
        c = np.stack(list(mat.values()), axis=3).reshape(64, -1)
        cells[i, a, b] = (idx, c)
    nodes = np.array(
        [(xy[i, j, r, 0], y[k], xy[i, j, r, 1], 1.0) for i, j, r, k in poles]
    )
    for key, (idx, c) in cells.items():
        h = c @ nodes[idx]
        cells[key] = (idx, c, h)
        assert np.max(abs(c.sum(1) - 1)) < 1e-13
        i, a, b = key
        direct = er[a] @ xy[i]
        # Tangential handles remain unchanged by radial insertion.
        z = h.reshape(4, 4, 4, 4)
        assert np.max(abs(z[:, :, :, [0, 2]] - direct[:, :, None, :])) < 1e-11
        assert np.max(abs(z[:, :, :, 1] - ed[b] @ y)) < 1e-11
        if np.max(abs(h.reshape(4, 4, 4, 4)[:, -1, :, 2] - bottom)) < 1e-10:
            clamp.append(key)
    assert clamp
    return SimpleNamespace(
        nodes=nodes,
        parts=cells,
        clamp=clamp,
        rk=rk,
        dk=dk,
        s=s,
        depth=depth,
        joins=joins,
    )


def retained(m, rm, level):
    nodes, charts = space.build(m, level)
    used = np.unique(
        np.concatenate(
            [v[0] for i, ch in enumerate(charts) if i not in rm for v in ch.values()]
        )
    )
    inv = np.full(len(nodes), -1)
    inv[used] = np.arange(len(used))
    charts = [
        {k: (inv[ids], c, h) for k, (ids, c, h) in ch.items()} if i not in rm else {}
        for i, ch in enumerate(charts)
    ]
    rear = SimpleNamespace(
        faces=[(i, j, d) for i, j, d in m.faces if i not in rm and j not in rm],
        cells=m.cells,
        right=m.right,
        caps=m.caps,
    )
    return rear, nodes[used], charts
