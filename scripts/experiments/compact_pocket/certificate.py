"""Exact check for one extruded single-span rational disk with four corner rails."""

from itertools import product
from math import comb

import sympy as sp

from iga import Parent, insert_volume_knot, span_intervals


def certify_parent(raw, singular):
    parent = Parent.parse(raw)
    for axis in (0, 1):
        knots = parent.knots_exact[axis]
        for knot in sorted(set(knots))[1:-1]:
            while parent.knots_exact[axis].count(knot) < parent.degree[axis]:
                insert_volume_knot(parent, axis, knot)
    p, q, axial = parent.degree
    if axial != 1:
        raise ValueError("the witness certificate requires linear axial spans")
    cells = []
    spans = [span_intervals(U, d) for U, d in zip(parent.knots_exact, parent.degree)]
    if singular and any(len(axis) != 1 for axis in spans[:2]):
        raise ValueError("the four corner rails must be in one transverse span")
    for (i, *_), (j, *_), (k, *_) in product(*spans):
        h = parent.h_exact[i - p : i + 1, j - q : j + 1, k - 1 : k + 1, :]
        cells.append(certify_span(parent.id, p, q, h, singular))
    return cells


def certify_span(parent_id, p, q, net, singular):
    u, v = sp.symbols("u v")
    h = sp.zeros(3, 1)
    heights = set()
    for i, j in product(range(p + 1), range(q + 1)):
        lo, hi = net[i, j]
        if list(lo[[0, 1, 3]]) != list(hi[[0, 1, 3]]) or lo[3] <= 0:
            raise ValueError("unsupported extrusion or weight")
        heights.add((lo[2] / lo[3], hi[2] / hi[3]))
        basis = (
            comb(p, i)
            * u**i
            * (1 - u) ** (p - i)
            * comb(q, j)
            * v**j
            * (1 - v) ** (q - j)
        )
        h += basis * sp.Matrix([lo[0], lo[1], lo[3]])
    if len(heights) != 1 or next(iter(heights))[1] <= next(iter(heights))[0]:
        raise ValueError("expected constant positive extrusion")
    numerator = sp.Poly(sp.Matrix.hstack(h, h.diff(u), h.diff(v)).det(), u, v)
    if numerator.is_zero:
        raise ValueError("identically singular transverse map")
    m, n = numerator.degree_list()

    def bernstein(poly, depth=0):
        m, n = poly.degree_list()
        coefficients = {
            (i, j): sum(
                c
                * sp.Rational(comb(i, a), comb(m, a))
                * sp.Rational(comb(j, b), comb(n, b))
                for (a, b), c in poly.terms()
                if a <= i and b <= j
            )
            for i, j in product(range(m + 1), range(n + 1))
        }
        corners = set(product((0, m), (0, n)))
        if all(
            value == 0 if singular and k in corners else value > 0
            for k, value in coefficients.items()
        ):
            return min(x for x in coefficients.values() if x > 0)
        if singular or depth >= 3:
            raise ValueError(f"{parent_id}: inconclusive Bernstein bound")
        return min(
            bernstein(
                sp.Poly(
                    poly.as_expr().subs(
                        {u: (a + u) / 2, v: (b + v) / 2}, simultaneous=True
                    ),
                    u,
                    v,
                ),
                depth + 1,
            )
            for a, b in product((0, 1), repeat=2)
        )

    lower = bernstein(numerator)
    S = sp.Matrix([h[0] / h[2], h[1] / h[2]])
    derivatives = {}
    for a, b in product((0, 1), repeat=2) if singular else ():
        at = {u: a, v: b}
        rank = S.jacobian([u, v]).subs(at).rank()
        expr = numerator.as_expr()
        slopes = [
            expr.diff(u).subs(at) * (1 - 2 * a),
            expr.diff(v).subs(at) * (1 - 2 * b),
        ]
        if rank != 1 or min(slopes) <= 0:
            raise ValueError("rank or first-order bound failed")
        derivatives[str((a, b))] = list(map(str, slopes))
    return dict(
        parent=parent_id,
        degrees=[m, n],
        min_positive_bernstein=str(lower),
        inward_slopes=derivatives,
        rank_on_rails=2 if singular else None,
        vanishing_order=1 if singular else 0,
    )
