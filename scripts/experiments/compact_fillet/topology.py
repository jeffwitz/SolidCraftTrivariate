"""Conforming span restrictions, exact rational trace identities and Q2 ownership."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import comb
import numpy as np
from iga import DSU, Parent


@dataclass
class Cell:
    id: str
    parent: str
    bounds: tuple
    h: np.ndarray

    def nodes(self):
        for index in product(range(3), repeat=3):
            yield (
                index,
                tuple(a + (b - a) * F(i, 2) for i, (a, b) in zip(index, self.bounds)),
            )


def make_cells(body):
    cells = []
    for raw in body["parents"]:
        p = Parent.parse(raw)
        spans = []
        for d, U in zip(p.degree, p.knots_exact):
            if (
                U[0] != 0
                or U[-1] != 1
                or any(U.count(u) != d for u in set(U[1:-1]) if u not in (0, 1))
            ):
                raise ValueError("incompatible Bezier span restrictions")
            spans.append(
                [
                    (i, (U[i], U[i + 1]))
                    for i in range(d, len(U) - d - 1)
                    if U[i] < U[i + 1]
                ]
            )
        for i, sp in enumerate(product(*spans)):
            net = p.h_exact[
                tuple(slice(k - d, k + 1) for (k, _), d in zip(sp, p.degree))
            ]
            if min(net[..., 3].flat) <= 0:
                raise ValueError("nonpositive homogeneous weight")
            cells.append(Cell(f"{p.id}:{i}", p.id, tuple(ab for _, ab in sp), net))
    return cells


def side_cells(cells, reg):
    axis = reg["axis"]
    end = int(reg["upper"])
    tangents = [i for i in range(3) if i != axis]
    domain = [tuple(F(*x) for x in ab) for ab in reg["domain"]]
    out = {}
    for c in cells:
        if c.parent != reg["parent"] or c.bounds[axis][end] != end:
            continue
        intersect = [
            (max(c.bounds[a][0], lo), min(c.bounds[a][1], hi))
            for a, (lo, hi) in zip(tangents, domain)
        ]
        if any(lo >= hi for lo, hi in intersect):
            continue
        if any(r != c.bounds[a] for r, a in zip(intersect, tangents)):
            raise ValueError("partial analysis cell")
        key = tuple(
            tuple((v - lo) / (hi - lo) for v in ab)
            for ab, (lo, hi) in zip(intersect, domain)
        )
        if key in out:
            raise ValueError("duplicate boundary cell")
        out[key] = c
    if sum((a[1] - a[0]) * (b[1] - b[0]) for a, b in out) != 1:
        raise ValueError("incomplete interface or boundary")
    return out


def elevate(net, axis):
    net = np.moveaxis(net, axis, 0)
    d = len(net)
    return np.moveaxis(
        np.stack(
            [net[0]]
            + [F(i, d) * net[i - 1] + F(d - i, d) * net[i] for i in range(1, d)]
            + [net[-1]]
        ),
        0,
        axis,
    )


def oriented(value, o, flip):
    out = [flip(x) if o[k] else x for k, x in enumerate(value)]
    return out


def check_trace(c, d, l, r, o):
    axes = ["flip_first", "flip_second"]
    A = np.take(c.h, -1 if l["upper"] else 0, axis=l["axis"])
    B = np.take(d.h, -1 if r["upper"] else 0, axis=r["axis"])
    if o["swap"]:
        B = np.swapaxes(B, 0, 1)
    for k, name in enumerate(axes):
        if o[name]:
            B = np.flip(B, k)
        while A.shape[k] < B.shape[k]:
            A = elevate(A, k)
        while B.shape[k] < A.shape[k]:
            B = elevate(B, k)
    if not np.all(A * B[0, 0, 3] == B * A[0, 0, 3]):
        raise ValueError("rational trace differs after exact degree alignment")


def topology(body, cells):
    dsu = DSU()
    for c in cells:
        for _, pt in c.nodes():
            dsu.find((c.parent, pt))
    checks = 0
    for interface in body["interfaces"]:
        l, r, o = interface["first"], interface["second"], interface["orientation"]
        left, right = side_cells(cells, l), side_cells(cells, r)
        flips = [o["flip_first"], o["flip_second"]]

        def orient(vals, flip):
            v = oriented(vals, flips, flip)
            return tuple(reversed(v) if o["swap"] else v)

        for rect, c in left.items():
            dest = orient(rect, lambda ab: (1 - ab[1], 1 - ab[0]))
            d = right.pop(dest)
            check_trace(c, d, l, r, o)
            checks += 1
            by_index = dict(d.nodes())
            for ix, pt in c.nodes():
                if ix[l["axis"]] != 2 * int(l["upper"]):
                    continue
                tangent = orient(
                    [i for k, i in enumerate(ix) if k != l["axis"]], lambda i: 2 - i
                )
                other = list(tangent)
                other.insert(r["axis"], 2 * int(r["upper"]))
                dsu.union((c.parent, pt), (d.parent, by_index[tuple(other)]))
        if right:
            raise ValueError("unmatched boundary cells")
    roots = {
        root: i for i, root in enumerate(sorted(set(dsu.find(key) for key in dsu.p)))
    }
    ids = {
        c.id: np.array(
            [roots[dsu.find((c.parent, pt))] for _, pt in c.nodes()]
        ).reshape(3, 3, 3)
        for c in cells
    }
    return ids, checks
