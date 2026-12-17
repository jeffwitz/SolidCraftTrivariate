"""Experimental component-enriched Q2 solve. No global single-valued grid export."""

from collections import defaultdict
from contextlib import redirect_stdout
import sys
from time import monotonic

import numpy as np
from scipy import sparse
from mixed_connectivity import components, duplicate, statistics
from mixed_physical import check_job, integrate
from mixed_sections import bounds, level
import physical_thb as mech
from physical_hierarchy import transform


def split_integrals(model, grid, leaves, origins, indices, cancel):
    """Reuse single-fragment rows. Reintegrate multi-fragment leaves by source."""
    frame, masks, lay = grid
    M, F, stats = integrate(model, grid, cancel=cancel)
    active = np.flatnonzero(np.concatenate([m[:, 0] > 0 for m in M]))
    if not np.array_equal(active, np.unique(leaves)):
        raise ValueError("inconsistent occupied leaves")
    lo, hi = bounds(model)
    stats.update(moment_defect=0.0, load_defect=0.0)
    for d, frags in enumerate(indices):
        ids = leaves[frags] - lay["offsets"][d]
        m, f = M[d][ids], F[d][ids]
        n = np.array(masks[d].shape)
        h = (hi - lo) / [int(v) for v in n]
        for j in np.flatnonzero(np.bincount(ids) > 1):
            slots = np.flatnonzero(ids == j)
            row = lay["rows"][d][j : j + 1]
            x, y, z = lo + row[0] * h
            if any(
                z + h[2] > r[0]
                and x < r[3]
                and x + h[0] > r[2]
                and y < r[7]
                and y + h[1] > r[6]
                for r in model["caps"]
            ):
                raise ValueError("round in a fragmented leaf")
            seen = set()
            for k in slots:
                src = origins[frags[k]]
                if seen & src:
                    raise ValueError("one rail piece re-enters a fragmented leaf")
                seen.update(src)
                cover = dict(
                    sections=[model["sections"][i] for i in sorted(src)], caps=[]
                )
                part, load, s, _ = level(model, n, row, False, cover=cover)
                m[k], f[k] = part[0], load[0]
                stats["section_stations"] += s
            for key, delta, den in (
                ("moment_defect", m[slots].sum(0) - M[d][j], h.prod()),
                ("load_defect", f[slots].sum(0) - F[d][j], h[:2].prod()),
            ):
                defect = np.max(abs(delta)) / float(den)
                if not defect <= 1e-10:
                    raise ValueError("fragment sums disagree")
                stats[key] = max(stats[key], float(defect))
        if not (np.all(m[:, 0] > 0) and np.isfinite(m).all() and np.isfinite(f).all()):
            raise ValueError("unresolved fragment integrals")
        M[d], F[d] = m, f
    return M, F, stats


def full_mass(frame, trans, scales):
    """Normalize copies against the *unsplit* box support of their column."""
    w = np.array([1.0, 4.0, 1.0]) / 6
    full = np.kron(np.kron(w, w), w)
    mass = np.zeros(trans[0][0].shape[1])
    for (op, ids), scale in zip(trans, scales, strict=True):
        mass += (op[ids.ravel()].T @ np.tile(full, len(ids))) * np.prod(
            frame["h"] / scale
        )
    return mass


def incidence(parts, count):
    columns = [[] for _ in range(count)]
    for j, g in enumerate(parts):
        for i in g:
            columns[i].append(j)
    return columns


def paired(sites, source, columns, ground):
    """Odd reflection at the actual base, matched by material fragment."""
    pairs = {}
    for i, js in enumerate(columns):
        if not ground[i]:
            continue
        mates = {source[j]: j for j in js}
        for j in js:
            if sites[j, 2] >= 0:
                continue
            k = mates.get(source[j] + 1)
            if k is None or not np.array_equal(sites[k], sites[j] * [1, 1, -1]):
                raise ValueError("incomplete clamp on a component")
            if pairs.setdefault(j, k) != k:
                raise ValueError("incompatible clamp partners")
    if not pairs:
        raise ValueError("no grounded trace")
    return pairs


def extension(sites, parts, columns, pairs, ratio):
    """Only take donors with positive overlap on the very same fragment."""
    good = np.flatnonzero(
        (ratio >= 0.001) & ~np.isin(np.arange(len(sites)), list(pairs))
    )
    number = {j: k for k, j in enumerate(good)}
    rows, cols, data = [], [], []
    for j in range(len(sites)):
        if j in pairs:
            continue
        if j in number:
            rows.append(j)
            cols.append(number[j])
            data.append(1.0)
            continue
        donors = {k for i in parts[j] for k in columns[i] if k in number}
        ordered = sorted(donors, key=lambda k: (np.linalg.norm(sites[k] - sites[j]), k))
        if not ordered:
            raise ValueError("isolated weak component")
        diff = sites[ordered] - sites[j]
        V = np.column_stack([np.ones(len(diff)), diff])
        dist = np.linalg.norm(diff, axis=1)
        if np.any(dist == 0):
            raise ValueError("ambiguous component extension")
        weights = 1 / dist**2
        # Minimum weighted norm subject to constant and linear precision.
        target = np.array([1.0, 0.0, 0.0, 0.0])
        coeff = weights * np.linalg.lstsq(V.T * weights, target, rcond=None)[0]
        if not np.allclose(V.T @ coeff, target, atol=1.0e-10, rtol=0):
            raise ValueError("weak component lacks affine donors")
        rows.extend([j] * len(ordered))
        cols.extend(number[k] for k in ordered)
        data.extend(coeff)
    red = sparse.csr_matrix((data, (rows, cols)), shape=(len(sites), len(good)))
    ids = np.arange(len(sites))
    for j, k in pairs.items():
        ids[j] = k
    ext = sparse.diags(np.where(ids == np.arange(len(ids)), 1.0, -1.0)) @ red[ids]
    return ext.tocsr(), good


def prepare(model, grid, cancel=False):
    origins = []
    leaves, groups = components(model, grid, origins=origins)
    source, indices, trans = duplicate(grid, leaves, groups)
    M, F, stats = split_integrals(model, grid, leaves, origins, indices, cancel)
    frame, _, lay = grid
    original, nodes = transform(*grid)
    sites = nodes[source]
    ratio, _ = mech.support(frame, M, F, trans, lay["scales"])
    ratio *= (
        full_mass(frame, trans, lay["scales"])
        / full_mass(frame, original, lay["scales"])[source]
    )
    if not (np.isfinite(ratio).all() and np.all(ratio > 0)):
        raise ValueError("unresolved component support")
    parts = [p for g in groups for p in g]
    columns = incidence(parts, len(leaves))
    # Positive area at the bottom requires a constant lower z graph.
    z = bounds(model)[0][2]
    base = {k for k, r in enumerate(model["sections"]) if all(v == z for v in r[3])}
    ground = [
        bool(r & base) and row[2] == 0
        for r, row in zip(origins, np.vstack(lay["rows"])[leaves])
    ]
    # Every material island needs its own clamp. Propagate over positive
    # overlaps, never over a common Greville point in empty space.
    reached = set()
    todo = [j for j, touch in enumerate(ground) if touch]
    touched = set()
    while todo:
        i = todo.pop()
        if i in reached:
            continue
        reached.add(i)
        for j in columns[i]:
            if j not in touched:
                touched.add(j)
                todo.extend(parts[j])
    if len(reached) != len(leaves):
        raise ValueError("unclamped material island")
    pairs = paired(sites, source, columns, ground)
    ext, free = extension(sites, parts, columns, pairs, ratio)
    stats.update(
        statistics(leaves, groups),
        clamp_pairs=len(pairs),
        extensions=len(sites) - len(pairs) - len(free),
        scalar_copies=len(source),
    )
    return dict(
        frame=frame,
        model=model,
        layout=lay,
        scales=lay["scales"],
        M=M,
        F=F,
        sites=sites,
        trans=trans,
        ext=ext,
        stats=stats,
        indices=indices,
        leaves=leaves,
        origins=origins,
        free=free,
    )


def solve_components(system, job):
    check_job(job)
    f = system["frame"]
    trans, M, F = system["trans"], system["M"], system["F"]
    scales = system["scales"]
    _, loads = mech.support(f, M, F, trans, scales)
    force = np.outer(loads, np.asarray(job["loads"][0]["vector_mpa"]) @ f["axes"])
    P = mech.vector_blocks(system["ext"])
    rhs = P.T @ force.ravel()
    if not np.linalg.norm(rhs) > 0:
        raise ValueError("empty reduced load")
    start = monotonic()
    with redirect_stdout(sys.stderr):
        K, A = mech.assembled(
            f, trans, M, scales, system["sites"], job["material"], P, start, None
        )
        U = P @ mech.factor(A, rhs)
        internal = K @ U
        res, rel = mech.equilibrium(P, force, rhs, U, internal, start)
    energy = float(U @ internal / 2)
    if not np.isfinite(energy) or energy <= 0:
        raise ValueError("invalid strain energy")
    summary = dict(
        system["stats"],
        free_dofs=len(rhs),
        relative_residual=float(rel),
        strain_energy_n_mm=energy,
        applied_force_n=(force.sum(0) @ f["axes"].T).tolist(),
        reaction_force_n=(res.reshape(-1, 3).sum(0) @ f["axes"].T).tolist(),
    )
    return summary, U.reshape(-1, 3)


def sample(system, coef, material, regions, params):
    """Evaluate inside source sweep or band regions, in the physical frame.

    Negative region indices -1, -2, ... denote original round bands.
    A world coordinate alone does not identify a branch of a split spline.
    """
    from physical_grid import elastic_field, shapes

    points = []
    model = system["model"]
    for i, uvw in zip(regions, params, strict=True):
        t, a, b = uvw
        if not all(0 < u < 1 for u in uvw):
            raise ValueError("use interior probes")
        if i >= 0:
            s = 1 - t
            x, y, Y, z, Z = np.array(model["sections"][i], float) @ [
                s**3,
                3 * t * s * s,
                3 * t * t * s,
                t**3,
            ]
            points.append([x, y + a * (Y - y), z + b * (Z - z)])
        else:
            z, Z, x, X, p, P, y, Y, q, Q = np.array(model["caps"][-1 - i], float)
            theta = t * np.pi / 2
            c = 1 - np.cos(theta)
            points.append(
                [
                    (1 - a) * (x + c * (p - x)) + a * (X + c * (P - X)),
                    (1 - b) * (y + c * (q - y)) + b * (Y + c * (Q - Y)),
                    z + (Z - z) * np.sin(theta),
                ]
            )
    f = system["frame"]
    xyz = model["origin"] + np.asarray(points) @ f["axes"].T
    lay = system["layout"]
    depth, row, t = mech.locate_leaf(f, lay, xyz)
    vals, grad = shapes(t, f["h"])
    grad *= lay["scales"][depth, None, :]
    local = np.empty((len(xyz), 27, 3))
    for d, ((op, ids), frags) in enumerate(zip(system["trans"], system["indices"])):
        by_leaf = defaultdict(list)
        for k, j in enumerate(frags):
            by_leaf[system["leaves"][j]].append((k, j))
        field = op @ coef
        for i in np.flatnonzero(depth == d):
            pair = by_leaf[lay["offsets"][d] + row[i]]
            match = [
                k
                for k, j in pair
                if regions[i] < 0 or regions[i] in system["origins"][j]
            ]
            if len(match) != 1:
                raise ValueError("ambiguous component at probe")
            local[i] = field[ids[match[0]]]
    return xyz, *elastic_field(f["axes"], vals, grad, local, material)
