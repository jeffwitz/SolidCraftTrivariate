"""Whole-strip cubic controls. Only enrich incident transverse Q2 entities.

Slots are genuine Bernstein ordinates, not interior displacement values.
The old nodal field is evaluated at the true nodal values first; its
L0 reproduction correction is unchanged. Add the part invisible there.
"""

import numpy as np
from scipy import sparse
from domain import reference
from strips import sweep_lines
from axial import smooth_hats
from physical import evaluate
from src.exact.bernstein import Q, derivative, elevate


def controls(lengths, smooth):
    h = np.array(lengths, dtype=object)
    if len(h) < 2 or min(h) <= 0:
        raise ValueError("invalid strip")
    n = len(h)
    if not smooth:
        idx = np.arange(3 * n).reshape(n, 3)
        idx = np.column_stack([idx, idx[:, 0] + 3])
        return Q(1) * np.eye(3 * n + 1, dtype=object)[idx]
    e = Q(1) * np.eye(2 * n + 2, dtype=object)
    pts = (
        [e[0]]
        + [
            (b * e[2 * i + 2] + a * e[2 * i + 3]) / (a + b)
            for i, (a, b) in enumerate(zip(h, h[1:]))
        ]
        + [e[-1]]
    )
    net = np.array([[pts[i], e[2 * i + 1], e[2 * i + 2], pts[i + 1]] for i in range(n)])
    for i in range(n - 1):
        if not np.array_equal(
            derivative(net[i])[-1] / h[i], derivative(net[i + 1])[0] / h[i + 1]
        ):
            raise ValueError("physical jet")
    return net


def scatter(nrows, ncols, rows, cols, local, stay, keep):
    i, j = np.nonzero(local)
    r = np.r_[stay, rows[:, i].ravel()]
    k = np.r_[stay, cols[:, j].ravel()]
    data = np.r_[np.ones(len(stay)), np.tile(local[i, j], len(rows))]
    return sparse.csr_matrix((data, (r, keep[k])), shape=(nrows, ncols))


def lines(body):
    ids, _, axes, _ = sweep_lines(body.m, False)
    levels = sorted({y for _, a, b, _ in axes.values() for y in (a, b)})
    a, b, d = ids.transpose(2, 0, 1)
    # First interior control reuses the Q2 midpoint slot, second is new.
    extra = np.arange(b.size).reshape(b.shape) + body.m.n
    full = np.column_stack(
        [np.stack([a, b, extra], axis=-1).reshape(len(ids), -1), d[:, -1]]
    )
    free = np.column_stack(
        [a[:, 0], np.stack([b, extra], axis=-1).reshape(len(ids), -1), d[:, -1]]
    )
    if len(np.unique(full)) != full.size:
        raise ValueError("dependent controls")
    old = np.column_stack([ids[:, :, :2].reshape(len(ids), -1), d[:, -1]])
    return ids, full, free, old, np.diff(levels)


def extension(c, mids):
    """For each incident midstation produce oriented reference offset t-1/2."""
    ref = reference(c.prism)[2]
    which = {int(v): i for i, v in enumerate(c.ids)}
    nodes = []
    tangent = []
    extra = []
    for i, v in enumerate(c.ids):
        if v not in mids:
            continue
        a, d, ix = mids[v]
        if a not in which or d not in which:
            raise ValueError("missing line ends")
        p, q = ref[which[a]], ref[which[d]]
        direction = q - p
        if (
            not np.array_equal((p + q) / 2, ref[i])
            or direction @ direction != 1
            or (c.prism and not direction[2])
        ):
            raise ValueError("not an incident axial entity")
        nodes.append(i)
        tangent.append(direction)
        extra.append(ix)
    if c.plug and 3 * len(nodes) != len(c.ids):
        raise ValueError("incomplete plug")
    return np.array(nodes, int), np.array(tangent), np.array(extra, int)


def extract(body, smooth):
    m = body.m
    ids, full, free, old, h = lines(body)
    net = controls(h, smooth)
    a, b, d = ids.transpose(2, 0, 1)
    n = m.n + b.size
    cols = free if smooth else full
    mask = np.ones(n, bool)
    if smooth:
        mask[d[:, :-1]] = False
    pos = mask.cumsum() - 1
    if not mask[cols].all():
        raise ValueError("eliminated free slot")
    mid = (net[:, 0] + 3 * net[:, 1] + 3 * net[:, 2] + net[:, 3]) / 8
    nodal = np.stack([net[:, 0], mid], axis=1).reshape(-1, net.shape[-1])
    diff = (net[:, 0] - 3 * net[:, 1] + 3 * net[:, 2] - net[:, 3]) / 4
    local = np.vstack([nodal, net[-1, -1], diff]).astype(float)
    ext = np.arange(m.n, n).reshape(b.shape)
    stay = np.setdiff1d(np.arange(m.n), old)
    scatter_to = scatter(
        n, int(mask.sum()), np.column_stack([old, ext]), cols, local, stay, pos
    )
    nodes = body.nodes
    xyz = np.vstack([nodes, np.zeros((b.size, 3))])
    xyz[b] = (2 * nodes[a] + nodes[d]) / 3
    xyz[ext] = (nodes[a] + 2 * nodes[d]) / 3
    xyz = xyz[mask]
    target = np.column_stack([nodes, np.ones(m.n)])
    ident = scatter_to @ np.column_stack([xyz, np.ones(len(xyz))])
    if max(abs(ident[: m.n] - target).max(), abs(ident[m.n :]).max()) > 1e-10:
        raise ValueError("lost physical coordinates")
    mids = {
        int(j): (i, k, t)
        for (i, j, k), t in zip(ids.reshape(-1, 3), ext.flat, strict=True)
    }
    return scatter_to, pos, xyz, mids


class Cubic:
    def __init__(self, body, kind):
        if kind not in ("c", "s"):
            raise ValueError(kind)
        self.key = body.key + kind
        self.kind = kind
        self.body = body
        self.smooth = kind == "s"
        self.inject, self.pos, self.xyz, mids = extract(body, self.smooth)
        self.n = len(self.xyz)
        self.free = np.ones(self.n, bool)
        self.top = np.zeros(self.n, bool)
        self.free[self.pos[sorted(body.m.essential["base"])]] = False
        self.top[self.pos[sorted(body.m.essential["top"])]] = True
        self.nfree = 3 * int(self.free.sum())
        self.tables = {}
        for c in body.m.cells:
            if not c.affected:
                continue
            i, v, extra = extension(c, mids)
            sub = self.inject[np.r_[c.cols, extra]]
            cols = np.unique(sub.indices)
            self.tables[c] = (cols, sub[:, cols].toarray(), i, v)

    def cols(self, c):
        return self.tables[c][0] if c.affected else self.pos[c.cols]

    def evaluate(self, c, r):
        x, j, u, g, b, _ = evaluate(c, r, hats=smooth_hats)
        if not c.affected:
            return x, j, u, g
        _, t, mid, v = self.tables[c]
        if len(mid):
            # b_mid = transverse nodal shape * 4t(1-t), without lift.
            # Multiplication by (t-1/2) has no effect at any Q2 node.
            value = b[0][:, mid]
            offset = (r - 0.5) @ v.T
            delta = (
                b[1:][:, :, mid].transpose(1, 2, 0) * offset[:, :, None]
                + value[:, :, None] * v
            )
            g = np.concatenate([g, delta @ np.linalg.inv(j)], axis=1)
            u = np.hstack([u, value * offset])
        return x, j, u @ t, t.T @ g


def transfers(body):
    """Independent inclusion maps by exact polynomial elevation on each strip."""
    m = body.m
    ids, full, free, old, h = lines(body)
    n = m.n + len(ids) * len(h)
    stay = np.setdiff1d(np.arange(m.n), old)
    mid = ids[:, :, 1]
    retain = np.ones(n, bool)
    retain[ids[:, 1:, 0]] = False
    keep = np.eye(2 * len(h) + 1, dtype=object) * Q(1)
    quad = keep[np.arange(3) + 2 * np.arange(len(h))[:, None]]
    quad[:, 1] = 2 * quad[:, 1] - (quad[:, 0] + quad[:, 2]) / 2
    high = np.array([elevate(q, 3) for q in quad])
    mat = np.vstack([high[:, :3].reshape(-1, len(keep)), high[-1, -1]]).astype(float)
    bc = scatter(n, m.n, full, old, mat, stay, np.arange(m.n))
    net = controls(h, True)
    mat = np.vstack([net[:, :3].reshape(-1, net.shape[-1]), net[-1, -1]]).astype(float)
    sc = scatter(n, int(retain.sum()), full, free, mat, stay, retain.cumsum() - 1)
    first = (bc @ body.inject)[retain]
    if abs(bc @ body.inject - sc @ first).max() > 1e-12 or not len(mid):
        raise ArithmeticError("nested inclusion")
    return bc, first, sc
