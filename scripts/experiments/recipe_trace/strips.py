"""A constructive smooth subspace in the swept plug, not a THB hierarchy."""

from collections import defaultdict, Counter
import numpy as np
from src.exact.bernstein import Q, split, derivative
from domain import reference
from physical import evaluate, params


def smooth(lengths):
    """Independent endpoint and cell middle Bernstein controls. Simple knots."""
    h = np.array(lengths, dtype=object)
    if len(h) < 2 or min(h) <= 0:
        raise ValueError("not a strip")
    a = np.eye(len(h) + 2, dtype=object) * Q(1)
    join = (
        [a[0]]
        + [
            (y * a[i + 1] + x * a[i + 2]) / (x + y)
            for i, (x, y) in enumerate(zip(h, h[1:]))
        ]
        + [a[-1]]
    )
    b = np.array([[join[i], a[i + 1], join[i + 1]] for i in range(len(h))])
    for i, net in enumerate(b):
        if i and not np.array_equal(
            derivative(b[i - 1])[-1] / h[i - 1], derivative(net)[0] / h[i]
        ):
            raise ArithmeticError("derivative match")
        if not (net.sum(1) == 1).all() or min(net.flat) < 0:
            raise ArithmeticError("partition")
        # Independent commutation of exact subdivision and differentiation
        for child, d in zip(split(net), split(derivative(net))):
            if not np.array_equal(2 * derivative(child), d):
                raise ArithmeticError("subdivision jet")
    y = np.r_[Q(0), h.cumsum()]
    coords = np.r_[y[0], (y[:-1] + y[1:]) / 2, y[-1]]
    if not np.array_equal(b @ coords, np.stack((y[:-1], coords[1:-1], y[1:]), axis=1)):
        raise ArithmeticError("affine strip")
    return b


def stations(c):
    # Closed exact tensor product with y: no residual cross terms allowed.
    h = c.net
    if not np.all(h[..., 3] == 1):
        raise ValueError("weighted")
    for i in [2] if c.prism else range(3):
        m = np.moveaxis(h, i, 0)
        a = m[0, 0, 0, 1]
        b = m[-1, 0, 0, 1]
        if a == b:
            continue
        y = np.array([a + (b - a) * Q(j, len(m) - 1) for j in range(len(m))])
        if not np.all(m[..., 1] == y[:, None, None]) or not np.all(
            m[..., [0, 2]] == m[:1, ..., [0, 2]]
        ):
            continue
        t = reference(c.prism)[2][:, i]
        return i, min(a, b), max(a, b), (t if b > a else 1 - t)
    raise ValueError("not a straight sweep")


def sweep_lines(m, interior):
    plug = [c for c in m.cells if c.plug]
    axes = {c: stations(c) for c in plug}
    levels = sorted({y for _, a, b, _ in axes.values() for y in (a, b)})
    z = smooth(np.diff(levels))
    n = len(levels)
    # A passing line needs nonvertex footprint data. Modifying the value
    # of a vertex would change the lift in adjacent and retained cells.
    outside = set(j for c in m.cells if not c.plug for j in c.ids)
    lines = defaultdict(set)
    hits = defaultdict(set)
    for c, (i, lo, hi, t) in axes.items():
        k = levels.index(lo)
        if levels[k + 1] != hi:
            raise ValueError("nonconforming layers")
        sites = reference(c.prism)[2]
        section = np.delete(sites, i, axis=1)
        for q in np.unique(section, axis=0):
            subset = np.flatnonzero((section == q).all(1))
            ids = c.ids[subset[np.argsort(t[subset])]]
            if len(ids) != 3:
                raise ValueError("not axial Q2")
            a, b, d = map(int, ids)
            lines[k, a].add((b, d))
            hits[k, a].add(c.index)
    excluded = (set(m.vertex) | outside) if interior else set()
    strips = []
    support = Counter()
    for k, j in lines:
        if k != 0 or j in excluded:
            continue
        run = []
        sizes = []
        for layer in range(n - 1):
            if len(lines[layer, j]) != 1:
                raise ValueError("line permutation")
            b, d = next(iter(lines[layer, j]))
            run.append([j, b, d])
            sizes.append(len(hits[layer, j]))
            j = d
        if excluded.intersection(np.ravel(run)):
            raise ValueError("changes fit or exterior")
        strips.append(run)
        for active in (z != 0).any(1).T:
            support[int(active @ np.array(sizes))] += 1
    ids = np.array(strips)
    if not len(strips) or len(np.unique(ids)) != len(ids) * (2 * n - 1):
        raise ValueError("strip dependence")
    return ids, z, axes, support


def construct(m):
    return sweep_lines(m, True)


def verify(m):
    ids, z, axes, support = construct(m)
    weights = np.random.default_rng(28417).normal(size=(len(ids), z.shape[2]))
    nodal = z.copy()
    nodal[:, 1] = (z[:, 0] + 2 * z[:, 1] + z[:, 2]) / 4
    data = np.zeros(m.n)
    data[ids] = np.einsum("ijk,nk->nij", nodal.astype(float), weights)
    if data[m.vertex].any():
        raise ValueError("fit pollution")
    cases = Counter()
    error = 0.0
    peak = 0.0
    for pair in m.internal:
        if not all(c.plug for c, s, poly in pair):
            continue
        axial = [len(set(poly[:, axes[c][0]])) == 1 for c, s, poly in pair]
        if axial[0] != axial[1]:
            raise ValueError("axis exchange")
        if not axial[0]:
            continue
        cases["wedge" if pair[0][0].prism else "box"] += 1
        sides = []
        for c, _, poly in pair:
            r, _ = params(poly, np.array([[0.23, 0.34], [0.33, 0.17], [0.4, 0.4]]))
            _, _, u, g, *_ = evaluate(c, r)
            sides.append(np.column_stack((u @ data[c.cols], data[c.cols] @ g)))
        error = max(error, float(abs(sides[1] - sides[0]).max()))
        peak = max(peak, float(abs(sides[0]).max()))
    if error > 1e-8 or not peak:
        raise ValueError("strip error")
    return dict(
        lines=len(ids),
        modes=len(ids) * z.shape[2],
        axial_faces=cases,
        cells_per_mode=support,
        max_interface_error=error,
        nontrivial_peak=peak,
    )
