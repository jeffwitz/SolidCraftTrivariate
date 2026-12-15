"""Integrate proven Cartesian factors of complete native charts analytically."""

from fractions import Fraction
from itertools import product
import numpy as np
from physical_grid import evaluate_rule, gauss, locate


def factors(parent, axes):
    # Work on original homogeneous controls, never on a sampled span or its AABB.
    net = np.asarray(parent["controls"], object).reshape(*parent["shape"], 4)
    if not all(type(v) is int for v in net.flat):
        net = np.vectorize(Fraction, otypes=[object])(net)
    if np.any(net[..., 3] <= 0):
        raise ValueError("nonpositive product weights")
    for d, j in product(range(3), repeat=2):
        k = np.argmax(abs(axes[j]))
        if (
            abs(axes[j, k]) != 1
            or np.count_nonzero(axes[j]) != 1
            or np.count_nonzero(axes[:, k]) != 1
        ):
            continue
        r = np.moveaxis(net, d, 0).reshape(parent["shape"][d], -1, 4)
        w = r[:, :, 3]
        if np.any(w * w[0, 0] != w[:1] * w[:, :1]):
            continue
        if np.any(r[:, :, j] * w[:, :1] != r[:, :1, j] * w):
            continue
        if all(np.array_equal(r[:, :, a] * w[:1], r[:1, :, a] * w) for a in range(3) if a != j):
            yield d, k


def powers(a, b, rows, dx):
    left, right = np.clip(np.array(sorted([a, b]))[:, None] / dx - rows, 0, 1)
    p = np.arange(1, 6)
    return (right[:, None] ** p - left[:, None] ** p) * (dx / p)


def deposit(frame, lay, begin, out, ends, axes, plane):
    for level, rows in enumerate(lay["rows"]):
        if not len(rows):
            continue
        dx = frame["h"] / lay["scales"][level]
        select = np.ones(len(rows), bool)
        for k in axes:
            a, b = sorted(ends[:, k])
            select &= (rows[:, k] < b / dx[k]) & (rows[:, k] + 1 > a / dx[k])
        if not select.any():
            continue
        r = rows[select]
        rows_out = begin[level] + np.flatnonzero(select)
        t = [powers(*ends[:, k], r[:, k], dx[k]) for k in axes]
        if plane is None:
            out[rows_out] += np.einsum("ni,nj,nk->nijk", *t).reshape(-1, 125)
            continue
        (k,) = axes
        ijk, w = plane
        pair = [j for j in range(3) if j != k]
        shape = (frame["n"] * lay["scales"][level])[pair]

        def index(data):
            return np.ravel_multi_index(data[:, pair].T, shape)

        x = ijk * lay["scales"][level]
        ids = np.clip(x.astype(int), 0, frame["n"] * lay["scales"][level] - 1)
        keys, inv = np.unique(index(ids), return_inverse=True)
        a, b = (x - ids)[:, pair].T
        mat = np.stack(
            [np.bincount(inv.ravel(), w * a**i * b**j) for i, j in product(range(5), repeat=2)], 1
        )
        columns = index(r)
        pos = np.searchsorted(keys, columns).clip(max=len(keys) - 1)
        take = keys[pos] == columns
        tensor = t[0][take, :, None] * mat[pos[take], None, :]
        out[rows_out[take]] += np.moveaxis(tensor.reshape(-1, 5, 5, 5), 1, k + 1).reshape(-1, 125)


def partition(body, cells, frame, lay, q, begin, pilots, panel_rules, subset):
    parents = {p["id"]: dict(factors(p, frame["axes"])) for p in body["parents"]}
    other, saved = [], []
    out = np.zeros((begin[-1], 125))
    box = prism = points = 0
    for i, c in enumerate(cells):
        axes = parents[c["native_parent_id"]]
        pilot = pilots[i] if pilots is not None else None
        if not axes:
            other.append(c)
            saved.append(pilot)
            continue
        net = np.asarray(c["field_xyz"])
        ends = (net[[0, -1]] - frame["origin"]) @ frame["axes"]
        if any(ends[0, k] == ends[1, k] for k in axes.values()):
            raise ValueError("unresolved product extent")
        if len(set(axes.values())) == 3:
            deposit(frame, lay, begin, out, ends, range(3), None)
            box += 1
            continue
        rules = panel_rules(c, frame, lay, gauss(1, q), pilot=pilot)
        d = max(axes, key=lambda a: len(rules[a][0]))
        rules[d] = np.array([0.5]), np.ones(1)
        x, w = evaluate_rule(c, np.array(c["field_degrees"]), net, rules, (d, 0.5))
        if subset:
            shape = tuple(len(r[0]) for r in rules)
            take = tuple(slice(1, None, 3) if i != d else slice(None) for i in range(3))
            x = x.reshape(*shape, 3)[take].reshape(-1, 3)
            w = w.reshape(shape)[take].ravel()
        ids, t = locate(frame, x)
        deposit(frame, lay, begin, out, ends, [axes[d]], (ids + t, w))
        prism += 1
        points += len(w)
    print("THB product spans", box, "boxes", prism, "prisms", len(other), "general", flush=True)
    return out, points, other, saved
