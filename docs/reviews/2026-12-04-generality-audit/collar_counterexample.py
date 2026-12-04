#!/usr/bin/env python3
"""Exact counterexample to the overly broad P2 nonexistence statement.

This is an audit witness, not a production construction or qualification.
It uses the input of nearly_flat_corner_cell_refuses at bad7788 exactly.
Every calculation below uses fractions; no floating-point tolerance is used.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path


def p(x, y, d=1):
    return Q(x, d), Q(y, d)


def cross(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def area2(poly):
    return sum(a[0] * b[1] - a[1] * b[0]
               for a, b in zip(poly, poly[1:] + poly[:1]))


def intersection(s, t):
    """Exact Sutherland-Hodgman clipping of two CCW convex polygons."""
    out = list(s)
    for a, b in zip(t, t[1:] + t[:1]):
        inp, out = out, []
        if not inp:
            break
        prev = inp[-1]
        dp = cross(a, b, prev)
        for cur in inp:
            dc = cross(a, b, cur)
            if (dp < 0) != (dc < 0):
                alpha = dp / (dp - dc)
                out.append(tuple(prev[k] + alpha * (cur[k] - prev[k]) for k in range(2)))
            if dc >= 0:
                out.append(cur)
            prev, dp = cur, dc
    return out


def corners(poly):
    return [cross(poly[i], poly[(i + 1) % 4], poly[(i + 2) % 4]) for i in range(4)]


def on_segment(a, b, x):
    return cross(a, b, x) == 0 and all(min(a[k], b[k]) <= x[k] <= max(a[k], b[k]) for k in range(2))


def segments_meet(a, b, c, d):
    return (cross(a, b, c) * cross(a, b, d) < 0 and
            cross(c, d, a) * cross(c, d, b) < 0) or any((
                on_segment(a, b, c), on_segment(a, b, d),
                on_segment(c, d, a), on_segment(c, d, b)))


def simple_boundary(poly):
    n = len(poly)
    for i, j in combinations(range(n), 2):
        if (i - j) % n in (1, n - 1):
            continue
        assert not segments_meet(poly[i], poly[(i + 1) % n],
                                 poly[j], poly[(j + 1) % n]), (i, j)
    for i, a in enumerate(poly):
        b, c = poly[(i + 1) % n], poly[(i + 2) % n]
        assert a != b
        assert cross(a, b, c) != 0 or on_segment(a, c, b)


e = p(0, 0)
outer = (p(1, 0), p(0, 1), p(-2, 3, 2), p(8, -19, 13),
         p(25, -48, 13), (Q(434, 39), Q(-128, 13)), p(192, -144, 13))
source = [(e, outer[2*i], outer[2*i+1], outer[2*i+2]) for i in range(3)]
lam = Q(1, 100)
a = tuple(lam * x for x in outer[0])
y = p(-2, 1, 100)
z = tuple(a[k] + y[k] for k in range(2))
b = tuple(lam * x for x in outer[-1])
zp = tuple(y[k] + b[k] for k in range(2))
points = outer + (b, zp, y, z, a)
residual_indices = ((0, 1, 10, 11), (1, 2, 9, 10), (2, 3, 4, 9),
                    (4, 5, 8, 9), (5, 6, 7, 8))
result = [(e, a, z, y), (e, y, zp, b)] + [tuple(points[i] for i in face) for face in residual_indices]

assert all(min(corners(face)) > 0 for face in source)
assert all(min(corners(face)) > 0 for face in result)
simple_boundary((e,) + outer)
for i, j in combinations(range(len(source)), 2):
    assert area2(intersection(source[i], source[j])) == 0, (i, j)
edges = Counter((u, v) for face in result for u, v in zip(face, face[1:] + face[:1]))
for u, v in list(edges):
    n = min(edges[u, v], edges[v, u])
    edges[u, v] -= n
    edges[v, u] -= n
boundary = {edge: n for edge, n in edges.items() if n}
expected = (e, a) + outer + (b,)
simple_boundary(expected)
expected_edges = dict(Counter(zip(expected, expected[1:] + expected[:1])))
assert boundary == expected_edges
assert all(n == 1 for n in boundary.values())
assert all((u, v) in boundary for u, v in zip(outer, outer[1:]))
assert sum(area2(face) for face in result) == sum(area2(face) for face in source) == Q(616, 13)
for i, j in combinations(range(len(result)), 2):
    assert area2(intersection(result[i], result[j])) == 0, (i, j)
assert sum(e in face for face in result) == 2

# Coverage relative to the original three cells, independently of total area:
# The old cells and the new cells are strictly convex and nonoverlapping.
# For each new cell, intersections with old cells sum to its full area;
# for each old cell, intersections with new cells sum to its full area.
for new in result:
    assert sum(area2(intersection(new, old)) for old in source) == area2(new)
for old in source:
    assert sum(area2(intersection(old, new)) for new in result) == area2(old)

encode = lambda poly: [[str(x) for x in v] for v in poly]
report = {
    'kind': 'exact rational audit counterexample; not production code',
    'source_commit': 'bad7788',
    'source_fixture': 'src/embedded_edge_templates/collar.rs::nearly_flat_corner_cell_refuses',
    'lambda': str(lam),
    'source_quads': [encode(face) for face in source],
    'result_quads': [encode(face) for face in result],
    'minimum_corner_determinants': [str(min(corners(face))) for face in result],
    'area2': '616/13',
    'fold_cells_at_E': 2,
    'total_quads': 7,
    'outer_chain_edges_unchanged': True,
    'source_and_result_boundary_simple': True,
    'source_cells_pairwise_nonoverlapping': True,
    'exact_oriented_boundary': True,
    'pairwise_intersection_areas_zero': True,
    'exact_bidirectional_cellwise_coverage': True,
    'extrusion': 'any positive affine height gives strict trilinear Jacobian',
    'limitations': ['A and B split the two material boundary rays, as a collar normally does.',
                    'Every external fan edge between consecutive outer vertices remains one unchanged affine edge.',
                    'New residual connectivity changes internal fan interfaces; this is preparation, not a persistent-parent edit.',
                    'No claim of a sufficient treatment radius or NURBS assembly compatibility is made.'],
    'analytic_family': {
        'inner': 'A=lambda*R0; Y=lambda*(-2,1); Z=A+Y; B=lambda*R6; Zp=Y+B',
        'strict_corner_sign_interval': '0 < lambda < 21/194',
        'note': 'The endpoint is from all 28 factored corner determinant inequalities; see analysis note.',
    },
}
path = Path(__file__).with_suffix('.json')
path.write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps({k: v for k, v in report.items() if k not in ('source_quads', 'result_quads')}, indent=2))
print('Full witness:', path)
