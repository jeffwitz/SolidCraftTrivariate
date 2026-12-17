"""Audit support connectivity of actual truncated columns on swept sections.

This optional diagnostic needs SymPy for simultaneous exact real root isolation.
All graph decisions are on the original material, before quadrature regrouping.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import pairwise
from math import ceil, floor
import numpy as np
from scipy import sparse
from mixed_cover import lower
from mixed_sections import bounds
from physical_grid import OFF
from physical_hierarchy import transform


def cuts(rows):
    """One rational interior witness for each open sign-invariant interval."""
    import sympy as sp

    t = sp.Symbol("t")
    p = [sp.Poly(t, t), sp.Poly(t - 1, t)]
    for a, b, c, d in sorted(set(rows)):
        # Integer level crossings on the finest grid. Constant interface
        # graphs coinciding with a plane stay in the transverse partition.
        if a == b == c == d:
            continue
        lo, hi = min(a, b, c, d), max(a, b, c, d)
        for k in range(floor(lo) + 1, ceil(hi)):
            p.append(
                sp.Poly.from_list(
                    [d - 3 * c + 3 * b - a, 3 * (a - 2 * b + c), 3 * (b - a), a - k],
                    t,
                    domain=sp.QQ,
                )
            )
    roots = sp.intervals(p, strict=True, inf=0, sup=1)
    if len(roots) < 2 or roots[0][0] != (0, 0) or roots[-1][0] != (1, 1):
        raise ValueError("missing endpoint roots")
    for (a, m), (b, _) in pairwise(roots):
        if a[1] >= b[0] or (a[0] > 0 and any(v > 1 for v in m.values())):
            raise ValueError("unresolved or tangential interior grid contact")
        yield Q((a[1] + b[0]) / 2)


def slabs(model, shape):
    for row in model["sections"] + model["caps"]:
        if not all(isinstance(v, (int, Q)) for v in row.flat):
            raise ValueError("exact section coefficients required")
    lo, hi = bounds(model)
    step = (hi - lo) / [int(n) for n in shape]
    # A nested perimeter round retracts vertically onto its lower face
    # inside the same top voxel, provided that no z plane cuts its height.
    for z, Z, a, b, u, v, c, d, w, q in model["caps"]:
        if not (
            hi[2] - step[2] < z < Z == hi[2] and a <= u < v <= b and c <= w < q <= d
        ):
            raise ValueError("round exceeds top voxel or expands")
    parts = defaultdict(list)
    for index, row in enumerate(model["sections"]):
        x, *box = [
            tuple((v - lo[k]) / step[k] for v in rail)
            for k, rail in zip((0, 1, 1, 2, 2), row, strict=True)
        ]
        if (
            not all(a < b for a, b in pairwise(x))
            or not lower(*box[:2])
            or not lower(*box[2:])
        ):
            raise ValueError("unordered section")
        parts[x].append((index, box))
    prev = 0
    for x, entries in sorted(parts.items()):
        indices, boxes = zip(*entries)
        if x[0] != prev:
            raise ValueError("incomplete sweep")
        prev = x[3]
        for k in (0, 2):
            rails = sorted({g for b in boxes for g in b[k : k + 2]})
            if not all(lower(a, b) for a, b in pairwise(rails)):
                raise ValueError("inconclusive transverse graph order")
        yield x, boxes, indices
    if prev != shape[0]:
        raise ValueError("incomplete sweep")


def clip(boxes, t):
    """Each positive slice of a rectangle in a transverse bin is connected."""
    u = 1 - t

    def at(row):
        a, b, c, d = row
        return u**3 * a + 3 * u * t * (u * b + t * c) + t**3 * d

    out = {}
    for p, r in enumerate(boxes):
        a, b, c, d = map(at, r)
        if a == b or c == d:
            continue
        for j in range(floor(a), ceil(b)):
            for k in range(floor(c), ceil(d)):
                out[p, j, k] = (max(a, j), min(b, j + 1), max(c, k), min(d, k + 1))
    return out


def overlaps(a, b):
    return max(a[0], b[0]) < min(a[1], b[1])


class Graph:
    def __init__(self):
        self.parents = []
        self.leaf = []
        self.edges = set()

    def node(self, leaf):
        n = len(self.leaf)
        if n >= 500_000:
            raise ValueError("section topology budget")
        self.parents.append(n)
        self.leaf.append(int(leaf))
        return n

    def root(self, i):
        while self.parents[i] != i:
            self.parents[i] = self.parents[self.parents[i]]
            i = self.parents[i]
        return i

    def join(self, a, b, axis):
        # a is on the lower side. Inside one leaf all active columns
        # are positive. Keep directional trace checks for other faces.
        if self.leaf[a] == self.leaf[b]:
            self.parents[self.root(a)] = self.root(b)
        else:
            self.edges.add((a, b, axis))

    def transverse(self, atoms, ids):
        for axis in (1, 2):
            low = defaultdict(list)
            high = defaultdict(list)
            for key, box in atoms.items():
                a, b, c, d = box if axis == 1 else (*box[2:], *box[:2])
                low[a].append((ids[key], (c, d)))
                high[b].append((ids[key], (c, d)))
            for plane in low.keys() & high.keys():
                for a, i in high[plane]:
                    for b, j in low[plane]:
                        if overlaps(i, j):
                            self.join(a, b, axis)

    def station(self, left, right, prev, ids):
        by_bin = defaultdict(list)
        for k, r in left.items():
            by_bin[k[1:]].append((prev[k], r))
        for k, r in right.items():
            for a, other in by_bin[k[1:]]:
                if overlaps(other, r) and overlaps(other[2:], r[2:]):
                    self.join(a, ids[k], 0)


def material(model, lay, origins=None):
    owner = []
    G = Graph()
    lookup = lay["lookup"]
    prev = left = {}
    for x, boxes, indices in slabs(model, lookup.shape):
        rows = [x] + [g for b in boxes for g in b]
        for interval, t in enumerate(cuts(rows)):
            i = floor(
                sum(
                    v * w
                    for v, w in zip(
                        x,
                        ((1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3),
                    )
                )
            )
            atoms = clip(boxes, t)
            ids = {k: G.node(lookup[i, k[1], k[2]]) for k in atoms}
            if origins is not None:
                owner.extend(indices[k[0]] for k in atoms)
            G.transverse(atoms, ids)
            if interval == 0:
                G.station(left, clip(boxes, Q(0)), prev, ids)
            else:
                # A nonempty span present on both sides of a simple
                # grid event has a positive-area common section there.
                for k in prev.keys() & ids.keys():
                    G.join(prev[k], ids[k], 0)
            prev = ids
        left = clip(boxes, Q(1))
    nodes = {
        i: j for j, i in enumerate(i for i in range(len(G.leaf)) if G.root(i) == i)
    }
    leaves = np.array([G.leaf[i] for i in nodes], int)
    edges = {(nodes[G.root(a)], nodes[G.root(b)], axis) for a, b, axis in G.edges}
    if origins is not None:
        origins.extend(set() for _ in leaves)
        for i, k in enumerate(owner):
            origins[nodes[G.root(i)]].add(k)
    return leaves, edges


def columns(op, ids):
    if (op.data < 0).any():
        raise ValueError("signed THB extraction")
    op = op.tocsr(copy=True)
    op.eliminate_zeros()
    rows = [set(op.indices[a:b]) for a, b in pairwise(op.indptr)]
    for group in ids:
        terms = [rows[i] for i in group]
        active = set.union(*terms)
        trace = [
            [
                set.union(*(v for v, k in zip(terms, OFF[:, axis]) if k != skip))
                for skip in (2, 0)
            ]
            for axis in range(3)
        ]
        yield active, trace


def components(model, grid, *, origins=None):
    frame, masks, lay = grid
    layers, sites = transform(frame, masks, lay)
    basis = [v for op, ids in layers for v in columns(op, ids)]
    leaves, edges = material(model, lay, origins)
    # Restrict the material graph to the positive set of each truncated
    # column. A path outside that support cannot connect its fragments.
    forests = [{} for _ in sites]
    for i, leaf in enumerate(leaves):
        for col in basis[leaf][0]:
            forests[col][i] = i

    def root(f, i):
        while f[i] != i:
            f[i] = f[f[i]]
            i = f[i]
        return i

    for i, j, axis in sorted(edges):
        a = basis[leaves[i]][1][axis][1]
        b = basis[leaves[j]][1][axis][0]
        if a != b:
            raise ValueError("inconsistent THB traces")
        for col in a:
            f = forests[col]
            f[root(f, i)] = root(f, j)
    groups = []
    for f in forests:
        pieces = defaultdict(list)
        for i in f:
            pieces[root(f, i)].append(i)
        groups.append(list(pieces.values()))
    return leaves, groups


def audit(model, grid):
    return statistics(*components(model, grid))


def statistics(leaves, groups):
    return dict(
        material_leaves=len(set(leaves)),
        fragments=len(leaves),
        multiple_fragment_leaves=int((np.bincount(leaves) > 1).sum()),
        active_columns=sum(bool(g) for g in groups),
        split_columns=sum(len(g) > 1 for g in groups),
        additional_scalar_columns=sum(max(len(g) - 1, 0) for g in groups),
    )


def duplicate(grid, leaves, groups):
    """Extract one independent column per component in fragment order per level.

    Folding the new columns back into their sources must recover every row
    of the original restricted extraction, including coarse/fine transitions.
    """
    layers, sites = transform(*grid)
    lay = grid[2]
    source = np.repeat(np.arange(len(sites)), list(map(len, groups)))
    fold = sparse.csr_matrix(
        (np.ones(len(source)), (np.arange(len(source)), source)),
        shape=(len(source), len(sites)),
    )
    assigned = [{} for _ in leaves]
    for j, (col, part) in enumerate((i, p) for i, g in enumerate(groups) for p in g):
        for frag in part:
            if col in assigned[frag]:
                raise ValueError("duplicate membership")
            assigned[frag][col] = j
    trans, fragments = [], []
    for d, (op, ids) in enumerate(layers):
        idx = np.flatnonzero(lay["levels"][leaves] == d)
        rows = ids[leaves[idx] - lay["offsets"][d]].ravel()
        base = op.tocsr()[rows]
        base.eliminate_zeros()
        atom = np.repeat(np.repeat(idx, len(OFF)), np.diff(base.indptr))
        indices = np.fromiter(
            (assigned[i][j] for i, j in zip(atom, base.indices, strict=True)), int
        )
        expanded = sparse.csr_matrix(
            (base.data, indices, base.indptr), shape=(len(rows), len(source))
        )
        if (expanded @ fold - base).nnz:
            raise ValueError("component extraction lost the original field")
        fragments.append(idx)
        trans.append((expanded, np.arange(len(rows)).reshape(-1, len(OFF))))
    return source, fragments, trans
