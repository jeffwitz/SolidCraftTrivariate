"""Exact Bernstein hull tests on the stored binary64 guide nets (not the CAD)."""

from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import numpy as np
import sympy as sp
from bands import Band
from material_intervals import require
from native_domain import setup


@lru_cache(None)
def extraction(knots, end, extend):
    # SymPy supplies the exact piecewise polynomials. Convert each polynomial
    # by its endpoint values and derivatives in its own local parameter.
    x = sp.Symbol("x")
    t = list(map(sp.Rational, map(float, knots)))
    edges = sorted({k for k in t if k <= sp.Rational(float(end))})
    B = sp.bspline_basis_set(3, t, x)
    rows = []
    for i, (a, b) in enumerate(zip(edges, edges[1:])):
        m = (a + b) / 2
        if i == 0:
            a -= sp.Rational(extend)
        cols = []
        for f in B:
            p = next(expr for expr, cond in f.args if cond.subs(x, m))
            v = p.subs(x, a)
            w = p.subs(x, b)
            g = p.diff(x) * (b - a) / 3
            cols.append([v, v + g.subs(x, a), w - g.subs(x, b), w])
        rows.extend(zip(*cols))
    return integers(np.array(rows, dtype=object))


def integers(values):
    rationals = [
        sp.Rational(*v.as_integer_ratio())
        if isinstance(v, np.floating)
        else sp.Rational(v)
        for v in values.flat
    ]
    scale = lcm(*(int(v.q) for v in rationals))
    return np.array([int(v * scale) for v in rationals], object).reshape(
        values.shape
    ), scale


def patches(b):
    U, du = extraction(tuple(b.u.t), 1, 0)
    V, dv = extraction(tuple(b.r.t), b.end, 1 / 1024)
    p, dp = integers(b.net.reshape(len(b.u.c), len(b.r.c), 2))
    q = np.stack([U @ a @ V.T for a in p.transpose(2, 0, 1)], axis=-1)
    return q.reshape(len(U) // 4, 4, len(V) // 4, 4, 2).transpose(
        0, 2, 1, 3, 4
    ), du * dv * dp


def orientation(p):
    # Partial derivatives are convex combinations of scaled forward
    # differences. The physical order is X, depth, Z and angular runs back.
    a = np.diff(p, axis=0).reshape(-1, 2)
    b = np.diff(p, axis=1).reshape(-1, 2)
    cross = np.outer(a[:, 1], b[:, 0]) - np.outer(a[:, 0], b[:, 1])
    return cross.min()


def simple_rim(P):
    # A strictly monotone projection makes each boundary arc simple. Separate
    # all hull pairs, allowing exactly the common point of consecutive arcs.
    rim = [
        *P[:, 0, :, 0],
        *P[-1, :, -1, :],
        *P[::-1, -1, ::-1, -1],
        *P[0, ::-1, 0, ::-1],
    ]
    for i, p in enumerate(rim):
        require(np.array_equal(p[0], rim[i - 1][-1]), "open chart")
        require(np.all(np.diff(p, axis=0) @ (p[-1] - p[0]) > 0), "arc not monotone")
    for i, j in combinations(range(len(rim)), 2):
        a, b = rim[i], rim[j]
        if i == 0 and j == len(rim) - 1:
            a, b = b, a
        if j == i + 1 or (i == 0 and j == len(rim) - 1):
            x = a[-1] - a[-2]
            y = b[1] - b[0]
            v = x * max(abs(y)) + y * max(abs(x))
            require(
                (a[:-1] @ v).max() < a[-1] @ v < (b[1:] @ v).min(), "adjacent hulls"
            )
        elif not ((a.max(0) < b.min(0)) | (b.max(0) < a.min(0))).any():

            def separated(v):
                x, y = a @ v, b @ v
                return x.max() < y.min() or y.max() < x.min()

            require(
                any(
                    separated([q[1] - p[1], p[0] - q[0]])
                    for c in (a, b)
                    for p, q in combinations(c, 2)
                ),
                "intersecting rim hulls",
            )
    return len(rim)


def check(b, d, traces):
    P, scale = patches(b)
    require(
        np.array_equal(P[1:, :, 0], P[:-1, :, -1])
        and np.array_equal(P[:, 1:, :, 0], P[:, :-1, :, -1]),
        "open spans",
    )
    lower = min(orientation(p) for p in P.reshape(-1, 4, 4, 2))
    require(lower > 0, "unresolved orientation")
    n = simple_rim(P)
    lo = P.reshape(-1, 2).min(0)
    hi = P.reshape(-1, 2).max(0)
    require(
        lo[0] > scale * sp.Rational(float(d.box[0, 0]))
        and hi[0] < scale * sp.Rational(float(d.box[0, 1]))
        and lo[1] > scale * sp.Rational(float(d.box[2, 0]))
        and hi[1] < scale * sp.Rational(float(d.box[2, 1] - d.radius)),
        "stock",
    )
    bore = np.vstack([c.c for c in traces.bore])
    require(
        d.bevel <= b.y0 < b.y1 <= d.depth
        and (
            b.y1 < bore[:, 1].min()
            or lo[0] > scale * sp.Rational(float(bore[:, 0].max()))
        ),
        "tool overlap",
    )
    return dict(
        patches=len(P) * P.shape[1],
        boundary_arcs=n,
        min_local_det_bound=9 * lower / scale**2,
        xmin=lo[0] / scale,
        xmax=hi[0] / scale,
    )


if __name__ == "__main__":
    d, _, t, _ = setup()
    results = [check(Band(d, k), d, t) for k in (False, True)]
    require(results[0]["xmax"] < results[1]["xmin"], "overlapping bands")
    print(results)
    Path("charts.json").write_text(json.dumps(results))
