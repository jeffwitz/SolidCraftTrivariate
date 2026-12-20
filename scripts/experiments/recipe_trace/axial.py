"""Complete corrected L0 trial spaces. No smoothing by postprocessing."""

from itertools import combinations
import numpy as np
from scipy import sparse
from domain import Mesh, reference
from clocks import check
from physical import evaluate, make
from strips import sweep_lines


def smooth_hats(c, r, h):
    if not c.edges:
        return h
    a = h.copy()
    for i, j, axis in c.edges:
        t = r[:, axis]
        # Extend s(t)-t with the transverse linear hat, including on the
        # other side of a lateral face. s(1-t)=1-s(t) handles reversal.
        side = h[:, :, i] + h[:, :, j]
        delta = side * (t * (1 - t) * (2 * t - 1))
        delta[axis + 1] += side[0] * (6 * t * (1 - t) - 1)
        a[:, :, i] -= delta
        a[:, :, j] += delta
    return a


def edges(c, selected):
    ref = reference(c.prism)[0]
    result = []
    for i, j in combinations(range(len(c.v)), 2):
        if tuple(sorted((c.v[i], c.v[j]))) not in selected:
            continue
        diff = ref[j] - ref[i]
        (k,) = np.flatnonzero(diff)
        if c.prism and k != 2:
            raise ValueError("not an axial prism edge")
        result.append((i, j, k) if diff[k] > 0 else (j, i, k))
    return result


def injection(m, ids, b, nodes):
    """Use endpoint values and middle Bernstein controls, not midpoints."""
    blocked = np.unique(ids[:, :, 2][:, :-1])
    keep = np.ones(m.n, bool)
    keep[blocked] = False
    pos = keep.cumsum() - 1
    control = np.column_stack([ids[:, 0, 0], ids[:, :, 1], ids[:, -1, 2]])
    if not keep[control].all():
        raise ValueError("dependent controls")
    # Each internal endpoint appears in two consecutive spans: scatter once.
    slots = np.column_stack([ids[:, :, 0:2].reshape(len(ids), -1), ids[:, -1, 2]])
    if not np.array_equal(
        np.unique(slots), np.unique(np.concatenate([c.ids for c in m.cells if c.plug]))
    ):
        raise ValueError("incomplete lines")
    t = b.copy()
    t[:, 1] = (b[:, 0] + 2 * b[:, 1] + b[:, 2]) / 4
    local = np.vstack([t[:, :2].reshape(-1, t.shape[2]), t[-1, -1]]).astype(float)
    i, j = np.nonzero(local)
    fixed = np.setdiff1d(np.arange(m.n), slots)
    rows = np.r_[fixed, slots[:, i].ravel()]
    cols = np.r_[fixed, control[:, j].ravel()]
    w = np.r_[np.ones(len(fixed)), np.tile(local[i, j], len(ids))]
    z = sparse.csr_matrix((w, (rows, pos[cols])), shape=(m.n, int(keep.sum())))
    x = nodes.copy()
    x[ids[:, :, 1]] = (
        2 * nodes[ids[:, :, 1]] - (nodes[ids[:, :, 0]] + nodes[ids[:, :, 2]]) / 2
    )
    xy = x[keep]
    if max(abs(z @ xy - nodes).max(), abs(z @ np.ones(len(xy)) - 1).max()) > 1e-10:
        raise ValueError("lost affine coordinates")
    return z, pos, xy


class Body:
    def __init__(self, key):
        self.key = key
        m = self.m = Mesh.load(key)
        self.nodes = make(m, 0)
        ids, b, axes, support = sweep_lines(m, False)
        self.lines = len(ids)
        self.inject, self.pos, self.xyz = injection(m, ids, b, self.nodes)
        active = np.zeros(m.n, bool)
        active[ids] = True
        vertex = {int(k): i for i, k in enumerate(m.vertex)}
        selected = set()
        for a, b, d in ids.reshape(-1, 3):
            if (a in vertex) != (d in vertex):
                raise ValueError("mismatched columns")
            if a in vertex:
                selected.add(tuple(sorted((vertex[a], vertex[d]))))
        self.faces = []
        for pair in m.internal:
            check(pair)
            if all(c.plug for c, s, p in pair):
                flags = [len(set(p[:, axes[c][0]])) == 1 for c, s, p in pair]
                if flags[0] != flags[1]:
                    raise ValueError("inconsistent axial plane")
                tag = "axial" if flags[0] else "lateral"
            else:
                tag = "mantle" if any(c.plug for c, s, p in pair) else "remaining"
            self.faces.append(tag)
        for c in m.cells:
            c.edges = edges(c, selected)
            if c.plug and len(c.edges) * 2 != len(c.v):
                raise ValueError("incomplete axial lift")
            # Exact Q2 boxes have identically zero lift. Do not retain
            # floating roundoff as new long-range stiffness couplings.
            if not c.prism and max(c.degree) <= 2 and np.all(c.net[..., 3] == 1):
                c.cols = np.sort(c.ids)
                c.local = np.searchsorted(c.cols, c.ids)
                c.fit = np.zeros((3 * len(c.v), len(c.cols)))
            c.affected = bool(c.edges) or bool(active[c.cols].any())
            if c.affected:
                sub = self.inject[c.cols]
                ix = np.unique(sub.indices)
                c.reduced = ix, sub[:, ix].toarray()
            else:
                c.reduced = self.pos[c.cols], None
            if {"base", "top"} & set(c.tags.values()) and (
                c.edges or active[c.ids].any()
            ):
                raise ValueError("sweep meets support")
        if any(active[list(m.essential[k])].any() for k in ("base", "top")):
            raise ValueError("touched essential trace")


class Trial:
    def __init__(self, body, kind):
        if kind not in ("0", "b", "1"):
            raise ValueError("unknown variant")
        self.body = body
        self.kind = kind
        self.key = body.key + kind
        self.smooth = kind == "1"
        self.xyz = body.xyz if self.smooth else body.nodes
        self.n = len(self.xyz)
        self.free = np.ones(self.n, bool)

        def trace(tag):
            idx = sorted(body.m.essential[tag])
            return body.pos[idx] if self.smooth else idx

        self.free[trace("base")] = False
        self.top = np.zeros(self.n, bool)
        self.top[trace("top")] = True
        self.nfree = 3 * int(self.free.sum())

    def cols(self, c):
        return c.reduced[0] if self.smooth else c.cols

    def prolong(self, u):
        return self.body.inject @ u if self.smooth else u

    def evaluate(self, c, r):
        x, j, u, g, *_ = evaluate(c, r, hats=None if self.kind == "0" else smooth_hats)
        if self.smooth and c.reduced[1] is not None:
            t = c.reduced[1]
            u = u @ t
            g = t.T @ g
        return x, j, u, g
