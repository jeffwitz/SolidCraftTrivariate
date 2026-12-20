"""Conforming transverse modes on a plane cut through a swept lip.

Keys use the mesh's audited vertex identities. Only the plug needs a
straight sweep. On the outside the extension follows the face clocks,
including the interval in front of the floor. No fitted normal constraint.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
import numpy as np
from scipy import sparse
from domain import reference
from cubic import Cubic, transfers
from physical import base


@dataclass(frozen=True)
class Cap:
    axis: int
    end: int
    sign: int
    vertices: tuple


def plane(body):
    m = body.m
    floors = [(c, s) for c, s, _ in m.external if c.tags[s] == "floor"]
    ys = {y for c, s in floors for y in m.xyz[c.v[c.faces[s]], 1]}
    if len(ys) != 1 or not all(c.plug for c, s in floors):
        raise ValueError("missing or inconsistent floor")
    return ys.pop()


def section(c, mesh, y):
    ref = reference(c.prism)[0]
    h = mesh.xyz[c.v, 1] - y
    local = np.flatnonzero(h == 0)
    axes = np.flatnonzero(np.ptp(ref[local], axis=0) == 0)
    if len(axes) != 1 or 2 * len(local) != len(ref) or (c.prism and axes[0] != 2):
        raise ValueError("not a complete section")
    axis = int(axes[0])
    end = int(ref[local[0], axis])
    z = np.take(c.net, -end, axis=axis)
    if not (z[..., 1] == y * z[..., 3]).all():
        raise ValueError("not a planar restriction")
    sign = 1 if max(h) > 0 else -1
    if min(sign * h) < 0:
        raise ValueError("ambiguous side")
    (ids,) = [ids for ids in c.faces if set(ids) == set(local)]
    return Cap(axis, end, sign, tuple(map(int, c.v[ids])))


def edges(vertices):
    return {tuple(sorted(ab)) for ab in zip(vertices, vertices[1:] + vertices[:1])}


def seeds(body, y):
    """Key = ordered groups at the two ends of the odd parameter.
    Interior triangle bubbles have a single unoriented group.
    """
    keys = set()
    mantle = set()
    for tag, pair in zip(body.faces, body.m.internal, strict=True):
        if tag != "mantle":
            continue
        for c, s, _ in pair:
            face = c.v[c.faces[s]]
            lip = tuple(sorted(map(int, face[body.m.xyz[face, 1] == y])))
            if not lip:
                continue
            cap = section(c, body.m, y)
            ring = cap.vertices
            border = edges(ring)
            if (
                cap.sign != 1
                or lip not in border
                or c.plug != ("floor" in c.tags.values())
            ):
                raise ValueError("bad mantle section")
            mantle.add(lip)
            for i, j in border:
                if {i, j}.intersection(lip):
                    keys.add(((i,), (j,)))
            opp = tuple(sorted(set(ring) - set(lip)))
            interior = (tuple(sorted(ring)),) if c.prism else tuple(sorted((lip, opp)))
            keys.add(interior)
    if not mantle:
        raise ValueError("missing mantle")
    return sorted(keys), mantle


def index(body):
    y = plane(body)
    keys, lip = seeds(body, y)
    entities = [set(sum(k, ())) for k in keys]
    lookup = defaultdict(list)
    for i, ent in enumerate(entities):
        lookup[min(ent)].append(i)
    cell_map = {}
    seen = defaultdict(set)
    for c in body.m.cells:
        local = [i for v in c.v for i in lookup.get(v, ()) if entities[i].issubset(c.v)]
        if not local:
            continue
        if not c.affected or {"base", "top"}.intersection(c.tags.values()):
            raise ValueError("outside active ring or prescribed")
        cap = section(c, body.m, y)
        for i in local:
            ent = entities[i]
            if len(ent) == 2:
                if tuple(sorted(ent)) not in edges(cap.vertices):
                    raise ValueError("missing edge")
            elif ent != set(cap.vertices):
                raise ValueError("missing face")
            seen[i].add(cap.sign)
        cell_map[c] = (cap, sorted(local))
    if set(seen) != set(range(len(keys))) or any(1 not in s for s in seen.values()):
        raise ValueError("incomplete coverage")

    # On a cap only the value slot survives. On each lateral face the
    # incident edge transports both slots. Remote cap: zero first jet.
    def trace(face):
        c, s, _ = face
        if c not in cell_map:
            return set()
        cap, ix = cell_map[c]
        f = set(c.v[c.faces[s]])
        return {
            (i, 0 if set(cap.vertices) == f else cap.sign)
            for i in ix
            if entities[i] <= f
        }

    for a, b in body.m.internal:
        if trace(a) != trace(b):
            raise ValueError("open trace extension")
    counts = Counter(
        "lip" if tuple(sorted(e)) in lip else ("spoke" if len(e) == 2 else "interior")
        for e in entities
    )
    ids = [(i, k) for i in range(len(keys)) for k in [0, *sorted(seen[i])]]
    return keys, cell_map, ids, dict(counts)


def describe(c, cap, key):
    """Q2 midpoint slot, signed linear factor and its reference gradient."""
    if len(key) == 1:
        if not c.prism:
            raise ValueError("triangle bubble")
        return None
    a, b = key
    v, _, sites, *_ = reference(c.prism)
    coords = {i: q for i, q in zip(c.v, v)}
    lo, hi = [np.mean([coords[k] for k in group], axis=0) for group in (a, b)]
    mid = (lo + hi) / 2
    (j,) = np.flatnonzero((sites == mid).all(1))
    if c.prism:
        # Half the difference of endpoint barycentric coordinates.
        grads = np.array([[-1, -1, 0], [1, 0, 0], [0, 1, 0]])

        def bary(p):
            return grads[int(p[0] + 2 * p[1])]

        d = (bary(hi) - bary(lo)) / 2
    else:
        d = hi - lo
    if d[cap.axis] or d @ (hi - lo) != 1:
        raise ValueError("not a section direction")
    return j, mid, d


def shapes(c, cap, spec, r):
    """Pairs of functions grouped by entity, then the value and interior slots."""
    axis = cap.axis
    direction = 1 - 2 * cap.end
    t = direction * (r[:, axis] - cap.end)
    roof = np.array([(1 + 2 * t) * (1 - t) ** 2, 6 * t * (1 - t) ** 2]).T
    slope = np.array([-6 * t * (1 - t), 6 * (1 - t) * (1 - 3 * t)]).T * direction
    p = r.copy()
    p[:, axis] = cap.end
    b = base(c, p, 0)[1]
    h = np.empty((len(r), len(spec)))
    grad = np.zeros((*h.shape, 3))
    for k, item in enumerate(spec):
        if item is None:
            u, v = r[:, :2].T
            w = 1 - u - v
            h[:, k] = 27 * u * v * w
            grad[:, k, 0] = 27 * v * (w - u)
            grad[:, k, 1] = 27 * u * (w - v)
        else:
            j, mid, d = item
            z = (r - mid) @ d
            h[:, k] = 5 * b[0, :, j] * z
            grad[:, k] = 5 * (b[1:, :, j].T * z[:, None] + b[0, :, j, None] * d)
    grad[:, :, axis] = 0
    u = h[:, :, None] * roof[:, None, :]
    g = grad[:, :, None, :] * roof[:, None, :, None]
    g[:, :, :, axis] = h[:, :, None] * slope[:, None, :]
    return u.reshape(len(r), -1), g.reshape(len(r), -1, 3)


class Transverse:
    def __init__(self, body, kind):
        if kind not in ("d", "e"):
            raise ValueError("unknown patch")
        keys, cells, slots, self.counts = index(body)
        self.key = body.key + kind
        self.body = body
        self.kind = kind
        self.parent = f = Cubic(body, "c" if kind == "d" else "s")
        self.smooth = f.smooth
        self.n = f.n + len(slots)
        self.free = np.r_[f.free, np.ones(len(slots), bool)]
        self.top = np.r_[f.top, np.zeros(len(slots), bool)]
        self.nfree = 3 * int(self.free.sum())
        # Invertible shear: modal surplus = new coefficient minus the
        # old value at a common floor vertex. Retain partition of unity.
        vertex = body.m.vertex[[min(sum(keys[i], ())) for i, _ in slots]]
        self.anchors = f.pos[vertex]
        if not f.free[self.anchors].all() or f.top[self.anchors].any():
            raise ValueError("dependent or constrained anchor")
        self.xyz = np.vstack([f.xyz, f.xyz[self.anchors]])
        self.embed = sparse.eye(f.n, format="csr")[np.r_[np.arange(f.n), self.anchors]]
        lookup = {ik: j for j, ik in enumerate(slots)}
        self.local = {}
        for c, (cap, ix) in cells.items():
            spec = [describe(c, cap, keys[i]) for i in ix]
            j = np.array([lookup[i, k] for i in ix for k in (0, cap.sign)])
            target = f.cols(c)
            use = np.searchsorted(target, self.anchors[j])
            if not np.array_equal(target[use], self.anchors[j]):
                raise ValueError("not a local control")
            self.local[c] = (cap, spec, j, use, np.r_[target, f.n + j])

    def cols(self, c):
        return self.local[c][-1] if c in self.local else self.parent.cols(c)

    def evaluate(self, c, r):
        x, j, u, g = self.parent.evaluate(c, r)
        if c not in self.local:
            return x, j, u, g
        cap, spec, extra, use, _ = self.local[c]
        v, h = shapes(c, cap, spec, r)
        h = h @ np.linalg.inv(j)
        for k, i in enumerate(use):
            u[:, i] -= v[:, k]
            g[:, i] -= h[:, k]
        return x, j, np.hstack([u, v]), np.concatenate([g, h], axis=1)


def inclusions(d, e):
    if d.body is not e.body or d.kind != "d" or e.kind != "e":
        raise ValueError("different banks")
    sc = transfers(d.body)[2]
    n = len(d.anchors)
    ed = sparse.block_diag((sc, sparse.eye(n)), format="csr")
    if (ed @ e.embed - d.embed @ sc).nnz:
        raise ValueError("noncommuting diagram")
    return [(d.parent, d.embed, d), (e.parent, e.embed, e), (e, ed, d)]
