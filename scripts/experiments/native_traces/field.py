"""An element keeps its rational Q2 interior. Only its four traces may change."""

from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from native import lag, require


def shape(t):
    return np.stack(lag(t), axis=-1), np.stack(
        (4 * t - 3, 4 - 8 * t, 4 * t - 1), axis=-1
    )


def rational(basis, weights):
    p = [b * weights for b in basis]
    w = p[0].sum(axis=-1, keepdims=True)
    require(np.all(w > 0), "nonpositive denominator")
    vals = p[0] / w
    return [vals] + [(p0 - vals * p0.sum(axis=-1, keepdims=True)) / w for p0 in p[1:]]


def mapped(h, x, y):
    # The geometry never uses the field correction.
    def product2(a, b):
        return (a[:, :, None] * b[:, None, :]).reshape(len(a), 9)

    b = [product2(x[i], y[j]) for i, j in [(0, 0), (1, 0), (0, 1)]]
    h = h.reshape(9, 3)
    r = rational(b, h[:, 2])
    return r, [v @ (h[:, :2] / h[:, 2:]) for v in r]


class Element:
    def __init__(self, c, ids):
        self.cell = c
        self.h = np.asarray(c.h, float)
        self.faces = []
        self.center = ids[c.key(F(1, 2), F(1, 2))]
        all_ids = {self.center}
        cuts = [{0.0, 1.0}, {0.0, 1.0}]
        for edge in c.edges.values():
            for s in edge.segments:
                all_ids.update(ids[k] for k in s.keys)
                cuts[1 - edge.d].update([float(s.a), float(s.b)])
        self.gids = np.array(sorted(all_ids))
        local = {i: j for j, i in enumerate(self.gids)}
        self.interp = np.zeros((3, 3, len(local)))
        self.interp[1, 1, local[self.center]] = 1.0
        for (d, t), e in c.edges.items():
            segments = [
                (
                    float(s.a),
                    float(s.b),
                    np.array(s.w, float),
                    [local[ids[k]] for k in s.keys],
                )
                for s in e.segments
            ]
            interp = self.interp[2 * t, :, :] if d == 0 else self.interp[:, 2 * t, :]
            interp[:] = self.edge(segments, np.array([0.0, 0.5, 1.0]))[0]
            self.faces.append((d, t, segments, interp, np.asarray(e.net[:, 2], float)))
        self.breaks = list(map(sorted, cuts))

    def edge(self, segments, t):
        out = np.zeros((2, len(t), len(self.gids)))
        for a, b, w, indices in segments:
            rows = np.flatnonzero((t >= a) & ((t < b) | ((b == 1.0) & (t == 1.0))))
            if not len(rows):
                continue
            values, r = shape((t[rows] - a) / (b - a))
            val, der = rational([values, r / (b - a)], w)
            out[0][np.ix_(rows, indices)] = val
            out[1][np.ix_(rows, indices)] = der
        return out

    def evaluate(self, u, v):
        coords = u, v
        s = shape(u), shape(v)
        r, (xy, du, dv) = mapped(self.h, *s)
        base = self.interp.reshape(9, -1)
        f = [t @ base for t in r]
        for d, t, segments, interp, w in self.faces:
            # Lift the trace difference with the normal endpoint polynomial.
            # Endpoint differences vanish on both transverse edges.
            q = 1 - d
            common = self.edge(segments, coords[q])
            original = rational(s[q], w)
            value, derivative = [common[i] - original[i] @ interp for i in [0, 1]]
            values, dl = [a[:, 2 * t, None] for a in s[d]]
            f[0] += values * value
            f[1 + d] += dl * value
            f[1 + q] += values * derivative
        det = du[:, 0] * dv[:, 1] - du[:, 1] * dv[:, 0]
        require(np.min(det) > 0, "nonpositive planar map")
        dx = (dv[:, 1, None] * f[1] - du[:, 1, None] * f[2]) / det[:, None]
        dy = (du[:, 0, None] * f[2] - dv[:, 0, None] * f[1]) / det[:, None]
        return xy, det, (dx, dy, f[0])

    def blocks(self, order, xy):
        g, w = gauss(order)

        def rule(cuts):
            return [
                np.concatenate(v)
                for v in zip(
                    *[(a + (b - a) * g, (b - a) * w) for a, b in zip(cuts, cuts[1:])]
                )
            ]

        (u, a), (v, b) = map(rule, self.breaks)
        points, det, f = self.evaluate(np.repeat(u, len(v)), np.tile(v, len(u)))
        wt = np.kron(a, b) * det
        require(np.max(abs(f[2] @ xy[self.gids] - points)) < 1e-10, "field geometry")
        return {
            (i, j): f[i].T @ (wt[:, None] * f[j]) for i in range(3) for j in range(i, 3)
        }


@lru_cache(None)
def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2
