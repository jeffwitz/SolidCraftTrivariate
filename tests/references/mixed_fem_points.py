"""Physical station ownership on the sweep below the rounded end."""

from collections import defaultdict

import numpy as np
from mixed_separated import sample
from physical_grid import elastic_field, shapes
from physical_thb import locate_leaf


def weights(t):
    s = 1 - t
    return np.column_stack((s**3, 3 * t * s * s, 3 * t * t * s, t**3))


def invert(x, controls):
    if min(np.diff(controls)) < 0 or controls[-1] <= controls[0]:
        raise ValueError("require monotone sweep")
    u = np.zeros(len(x))
    v = np.ones(len(x))
    for _ in range(56):
        t = (u + v) * 0.5
        left = weights(t) @ controls < x
        u[left] = t[left]
        v[~left] = t[~left]
    t[x == controls[0]] = 0
    t[x == controls[-1]] = 1
    return weights(t)


def owners(model, world):
    """Return all closed material boxes containing each point. Never move a point."""
    x, y, z = ((world - model["origin"]) @ model["axes"]).T
    if any(z.max() >= float(c[0]) for c in model["caps"]):
        raise ValueError("outside sweep-only protocol")
    slabs = defaultdict(list)
    for i, section in enumerate(model["sections"]):
        slabs[tuple(section[0])].append((i, np.asarray(section[1:], float)))
    matches = []
    for rail, sections in slabs.items():
        controls = np.asarray(rail, float)
        ix = np.flatnonzero((x >= controls[0]) & (x <= controls[-1]))
        if not len(ix):
            continue
        xs, ids = np.unique(x[ix], return_inverse=True)
        b = invert(xs, controls)
        for i, graphs in sections:
            lo, hi, bottom, top = (b @ graphs.T)[ids].T
            hit = ix[(lo <= y[ix]) & (y[ix] <= hi) & (bottom <= z[ix]) & (z[ix] <= top)]
            if len(hit):
                matches.append((hit, np.full(len(hit), i)))
    return tuple(np.concatenate(a) for a in zip(*matches, strict=True))


def split_sampler(system, coef, material):
    """Map all candidates to one fragment per point before extracting gradients."""
    f, lay = system["frame"], system["layout"]
    ops = []
    matches = {}
    for d, ((op, ids), frags) in enumerate(
        zip(system["trans"], system["indices"], strict=True)
    ):
        ops.append((op @ coef, ids))
        for k, j in enumerate(frags):
            for src in system["origins"][j]:
                key = (system["leaves"][j], src)
                if key in matches:
                    raise ValueError("two branches of one source in a leaf")
                matches[key] = k

    def evaluate(xyz, indices, sources):
        depth, row, t = locate_leaf(f, lay, xyz)
        flat = lay["offsets"][depth] + row
        keys = zip(flat[indices], sources, strict=True)
        ks = np.fromiter(
            (matches.get(pair, -1) for pair in keys), int, count=len(indices)
        )
        chosen = np.full(len(xyz), -1)
        np.maximum.at(chosen, indices, ks)
        if (chosen < 0).any() or ((ks >= 0) & (chosen[indices] != ks)).any():
            raise ValueError("no unique material branch at station")
        sigma = np.empty((len(xyz), 3, 3))
        for i in range(0, len(xyz), 12000):
            sl = slice(i, i + 12000)
            v, grad = shapes(t[sl], f["h"])
            grad *= lay["scales"][depth[sl], None, :]
            local = np.empty((len(v), 27, 3))
            for d, (val, ids) in enumerate(ops):
                hit = depth[sl] == d
                local[hit] = val[ids[chosen[sl][hit]]]
            sigma[sl] = elastic_field(f["axes"], v, grad, local, material)[1]
        return sigma

    # Compare against the original parameter-based evaluator on each source.
    model = system["model"]
    ids = list(range(len(model["sections"])))
    x, _, s = sample(system, coef, material, ids, [[0.5, 0.4, 0.6]] * len(ids))
    # Upper sweep blocks extend alongside the cap. Their source is known
    # here, but the plane locator deliberately excludes the whole cap layer.
    np.testing.assert_allclose(
        evaluate(x, np.arange(len(ids)), ids), s, rtol=1e-10, atol=1e-10
    )
    z = ((x - model["origin"]) @ model["axes"])[:, 2]
    below = z < min(float(c[0]) for c in model["caps"])
    np.testing.assert_allclose(
        evaluate(x[below], *owners(model, x[below])), s[below], rtol=1e-10, atol=1e-10
    )
    return evaluate
