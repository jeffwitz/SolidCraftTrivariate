"""Exact local copy of a ruled turn, its underlying strip and a protected collar."""

from itertools import product
from operator import index

import numpy as np
from sympy import QQ

from chart import R, axes, dot, x, y, z
from mixed_bernstein import axial_c1, box_coefficients
from turn import candidates, difference


def select(body, cells, link):
    from native_analysis.traction_jump import face_pairs

    graph = {}
    for a, b, o, _ in face_pairs(body, cells):
        for p, q in ((a, b), (b, a)):
            if p in graph:
                raise ValueError("repeated face")
            graph[p] = (
                q,
                tuple(o.get(k, False) for k in ("swap", "flip_first", "flip_second")),
            )
    left, right = sorted([link["first"], link["second"]], key=lambda p: not p["upper"])
    # Start on the exact selected span, not just another contact of these parents.
    box = [[a / b for a, b in interval] for interval in left["domain"]]
    starts = [
        i
        for i, c in enumerate(cells)
        if c["native_parent_id"] == left["parent"]
        and c["domain"][0][1] == 1
        and c["domain"][1] == box[0]
        and c["domain"][2][0] == box[1][0]
    ]
    if len(starts) != 1:
        raise ValueError("ambiguous start")

    def across(i, d, e, f, h, reverse=False):
        item = graph.get((i, d, e))
        if not item or item[0][1:] != (f, h) or item[1] != (False, False, reverse):
            raise ValueError("unmatched neighbor")
        return item[0][0]

    ids = {}
    for s, i in enumerate((starts[0], across(starts[0], 0, 1, 0, 0))):
        if cells[i]["native_parent_id"] != (left, right)[s]["parent"]:
            raise ValueError("wrong link")
        ids["foot", s, 0] = across(i, 2, 0, 1, 1, True)
        for layer, k in enumerate((i, across(i, 2, 1, 2, 0))):
            ids["core", s, layer] = k
            ids["rim", s, layer] = across(k, 1, 1, 1, 0)
    if len(set(ids.values())) != len(ids):
        raise ValueError("folded neighborhood")
    for (r, s, layer), i in ids.items():
        if not s and across(i, 0, 1, 0, 0) != ids[r, 1, layer]:
            raise ValueError("strip connectivity")
        if not layer and r == "rim" and across(i, 2, 1, 2, 0) != ids[r, s, 1]:
            raise ValueError("layer connectivity")
        if cells[i]["rails"] != (
            [[[1, True], [2, True]]] if r == "rim" and layer else []
        ):
            raise ValueError("unexpected rails")
        # Unmasked faces of the compact columns must actually be exposed.
        free = {
            "core": [(2, 1)] * layer + [(1, 0)] * (1 - s),
            "rim": [(2, 1)] * layer + [(1, 1)],
            "foot": [(1, 0)] + [(2, 1)] * (1 - s),
        }
        if any((i, d, h) in graph for d, h in free[r]):
            raise ValueError("not exposed")
    if sum(
        f[0] in ids.values() and g[0] in ids.values() for f, (g, _) in graph.items()
    ) != 3 * len(ids):
        raise ValueError("additional internal contact")
    return ids


def restrict(parent, cell, t, points):
    # The sampled bounds are selectors only; all arithmetic uses exact cuts.
    tables = []
    for u, n, row, interval, size in zip(
        axes,
        parent["degrees"],
        parent["knots"],
        cell["domain"],
        parent["shape"],
        strict=True,
    ):
        knots = [QQ(*a) for a in row]
        cuts = sorted(set(knots))
        if (
            n < 1
            or cuts[0] != 0
            or cuts[-1] != 1
            or knots != [cuts[0]] + [a for a in cuts for _ in range(n)] + [cuts[-1]]
            or size != len(knots) - n - 1
        ):
            raise ValueError("expected full Bezier spans")
        lo, hi = (points.get(a) for a in interval)
        if lo is None or hi is None or not lo < hi:
            raise ValueError("unknown exact restriction")
        spans = [i for i, (a, b) in enumerate(zip(cuts, cuts[1:])) if a <= lo < hi <= b]
        if len(spans) != 1:
            raise ValueError("crosses knot")
        j = spans[0]
        a, b = cuts[j : j + 2]
        phi = (lo - a + (hi - lo) * u) / (b - a)
        tables.append(
            [
                (j * n + i, p.compose(u, phi))
                for i, p in next(axial_c1([0, 1], n, u)).items()
            ]
        )
    net = np.asarray(parent["controls"], object).reshape(*parent["shape"], 4)
    out = [R.zero] * 4
    for factors in product(*tables):
        ids, (p, q, r) = zip(*factors)
        *v, w = map(index, net[ids])
        w = QQ(w)
        if w <= 0:
            raise ValueError("nonpositive gauge")
        delta = difference(v, [o * w for o in t.origin])
        h = p * q * r
        for i, e in enumerate(t.triad):
            out[i] += h * (dot(delta, e) / dot(e, e))
        out[3] += h * w
    return tuple(p / out[3].get((0, 0, 0)) for p in out)


def original(body, cells, ids, t):
    pp = {p["id"]: p for p in body["parents"]}
    cuts = {QQ(1, 2)}
    for i in ids.values():
        for row in pp[cells[i]["native_parent_id"]]["knots"]:
            cuts.update(QQ(*v) for v in row)
    for link in body["interfaces"]:
        for side in ("first", "second"):
            for interval in link[side]["domain"]:
                cuts.update(QQ(*v) for v in interval)
    points = {float(q): q for q in cuts}
    if len(points) != len(cuts):
        raise ValueError("ambiguous rational cut")
    return {
        key: restrict(pp[cells[i]["native_parent_id"]], cells[i], t, points)
        for key, i in ids.items()
    }


def controls(p):
    return box_coefficients(p, p.degrees()) if p else (QQ.zero,)


def upper_section(section, width):
    Y, Z, W = section
    if W.diff(x) or W.diff(y) or Y.diff(x) or Z.diff(x) or min(controls(W)) <= 0:
        raise ValueError("not a positive section gauge")
    if (Y.compose(z, 0), Z.compose(z, 0), W.compose(z, 0)) != (
        1 + width * y,
        R.one / 2,
        R.one,
    ):
        raise ValueError("lower seam")
    if (
        Y.compose(y, 0) != W
        or Z.compose(y, 0) != W * (1 + z) / 2
        or Z.compose(z, 1) != W.compose(z, 1)
    ):
        raise ValueError("section boundary")
    A = Y.diff(z) * W - Y * W.diff(z)
    B = Z.diff(z) * W - Z * W.diff(z)
    D = Y.diff(y) * B - Z.diff(y) * A
    # The outer arc rises strictly up to its last point. The whole
    # section lies above the lower layer and to the right of the core.
    if min(controls(Y.diff(y))) <= 0 or min(controls(B)) < 0 or not B.compose(y, 1):
        raise ValueError("section not monotone")
    c = controls(D)
    if D.degree(y) < 1 or D.degree(z) < 1 or min(c[:-1]) <= 0 or c[-1] != 0:
        raise ValueError("not a simple protected rail")


def audit(t, maps):
    base = t.maps()
    width = maps["rim", 0, 0][1].diff(y)
    if not width.is_ground or width.get((0, 0, 0), 0) <= 0:
        raise ValueError("collar width")
    section = maps["rim", 0, 1][1:]
    upper_section(section, width)
    for s, (X, Y, _) in enumerate(base):
        for layer in range(2):
            if maps["core", s, layer] != (X, Y, (z + layer) / 2, R.one):
                raise ValueError("wrong core restriction")
        floor = maps["foot", s, 0]
        d = floor[2].diff(y)
        if (
            d.diff(y)
            or d.diff(z)
            or min(controls(d)) <= 0
            or floor != (X, Y.compose(y, 1 - z), d * (y - 1), R.one)
        ):
            raise ValueError("unexpected underlying strip")
        if not s and d.compose(x, 1) != maps["foot", 1, 0][2].diff(y).compose(x, 0):
            raise ValueError("floor gap")
        low = maps["rim", s, 0]
        L = low[0]
        if low[1:] != (1 + width * y, z / 2, R.one) or min(controls(L.diff(x))) <= 0:
            raise ValueError("lower collar fold")
        if L.compose(x, s) != X.compose(x, s) or any(
            L.compose(p, v) != X for p, v in [(y, 0), (z, 1)]
        ):
            raise ValueError("collar attachment")
        if not s and L.compose(x, 1) != maps["rim", 1, 0][0].compose(x, 0):
            raise ValueError("collar split")
        if maps["rim", s, 1] != (X * section[-1], *section):
            raise ValueError("upper collar not extruded")


def construct(body, cells, divisions):
    options = candidates(body, divisions)
    if not options:
        raise ValueError("no certified turn")
    _, index, t, a = options[0]
    ids = select(body, cells, body["interfaces"][index])
    maps = original(body, cells, ids, t)
    audit(t, maps)
    for s, (X, Y, _) in enumerate(t.maps(a)):
        for layer in range(2):
            maps["core", s, layer] = (X, Y, (z + layer) / 2, R.one)
    return t, a, ids, maps
