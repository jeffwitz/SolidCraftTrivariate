"""Companion diagnostic. Read stored, certified geometry, no volumes built here."""

import json
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np
from cvxopt import cholmod, matrix, spmatrix
from scipy import sparse
from scipy.interpolate import BSpline

from spline import evaluate, forms, point, product3


def knots(L):
    return [a / b for a, b in L]


def basis_grid(cuts, order):
    t = np.r_[np.zeros(4), cuts, np.ones(4)]
    fun = BSpline(t, np.eye(len(t) - 4), 3)
    x, w = np.polynomial.legendre.leggauss(order)
    a = np.r_[0.0, cuts, 1.0]
    pts = (a[:-1, None] + np.diff(a)[:, None] * (x + 1) * 0.5).ravel()
    wt = (np.diff(a)[:, None] * w * 0.5).ravel()
    return (None, fun(pts), fun(pts, 1), wt, fun)


def lift(seq, grid, lo, hi):
    bs = grid[-1]
    gp = np.array([np.mean(bs.t[i + 1 : i + 4]) for i in range(len(bs.c))])
    src = BSpline(seq, np.eye(len(seq) - seq.count(0.0)), seq.count(0.0) - 1)
    return np.linalg.solve(bs(gp), src(lo + (hi - lo) * gp))


def edge_grading(charts):
    """Continue knots from the free side of the two ends of the clamped arc.

    Use directed edges of the already matched analysis windows. Propagate
    only to the same strip of tensor lines, preserving relative orientation.
    """
    marked = set()
    chain = defaultdict(set)
    for i, (P, g, tag, b) in enumerate(charts):
        X = (P[:, :3] / P[:, 3:]).reshape(*(len(q[-1].c) for q in g), 3)
        for ax in range(2):
            for end in (0, -1):
                for a, c in product([0, -1], repeat=2):
                    idx = [a, c]
                    idx.insert(ax, end)
                    u = X[tuple(idx)]
                    idx[ax] = -1 - end
                    v = X[tuple(idx)]
                    key = (i, ax, end)
                    chain[tuple(np.r_[u, v].round(8))].add(key)
                    if (
                        any(
                            np.linalg.norm(u - [20.0, y, 5.0]) < 1e-8
                            for y in [20.0, 30.0]
                        )
                        and v[0] > u[0] + 1.0
                        and abs(v[1] - u[1]) < 1e-8
                    ):
                        marked.add(key)
    assert marked
    while True:
        n = len(marked)
        for shared in chain.values():
            if marked & shared:
                marked.update(shared)
        if len(marked) == n:
            break
    return marked


def material(body, level, order):
    assert len(body["parents"]) == 24 and level in range(4)
    if level != 3:
        yield from windows(body, level, order)
        return
    # Compare against level 1, adding only tangential refinement.
    charts = list(windows(body, 1, order))
    marked = edge_grading(charts)
    for i, (P, g, tag, b) in enumerate(charts):
        for k, axis, end in sorted(marked):
            if k != i:
                continue
            for t in [0.006, 0.035, 0.15, 0.45]:
                a = t if end == 0 else 1.0 - t
                bs = g[axis][-1]
                T = bs.insert_knot(a).c
                H = P.reshape(*(len(r[-1].c) for r in g), 4)
                P = np.moveaxis(
                    np.tensordot(T, H, axes=([1], [axis])), 0, axis
                ).reshape(-1, 4)
                g[axis] = basis_grid(sorted([*bs.t[4:-4], a]), order)
        yield P, g, tag, b


def windows(body, level, order):
    walls = {
        f["region"]["parent"]
        for f in body["boundary_regions"]
        if f["lineage"]["role"] == "floor_round"
    }
    for p in body["parents"]:
        shape = p["shape"]
        tall = shape[2] > 2
        ring = p["id"] in walls and not tall
        raw = np.array(p["controls"], float)
        seq = list(map(knots, p["knots"]))
        # Close only the analysis partitions needed to match traces.
        div = 2 if ring else (4 if p["degrees"][0] == 2 else 1) * 2 if tall else 1
        cuts = [np.linspace(0, 1, div + 1), sorted(set(seq[1])), sorted(set(seq[2]))]
        for iu, iv, iz in product(*(range(len(t) - 1) for t in cuts)):
            c = [[], [], []]
            if tall:
                c[1] = (
                    [0.5, 0.8, 0.93, 0.98]
                    if level == 0
                    else [0.35, 0.65, 0.82, 0.92, 0.97, 0.99]
                    if level == 1
                    else [0.25, 0.5, 0.7, 0.83, 0.92, 0.965, 0.985, 0.995]
                )
                if iz == 1:
                    c[2] = np.linspace(0, 1, level + 2)[1:-1]
                if iz == 2:
                    c[2] = (
                        [0.3]
                        if level == 0
                        else [0.1, 0.35, 0.7]
                        if level == 1
                        else [0.03, 0.12, 0.3, 0.55, 0.8]
                    )
            if iz == 0:
                c[2] = (
                    [0.65, 0.9]
                    if level == 0
                    else [0.5, 0.8, 0.93]
                    if level == 1
                    else [0.4, 0.68, 0.85, 0.94, 0.98]
                )
            if ring:
                c[1] = (
                    np.linspace(0, 1, level + 2)[1:-1]
                    if iv == 0
                    else (
                        [0.24]
                        if level == 0
                        else [0.09, 0.35]
                        if level == 1
                        else [0.035, 0.12, 0.32, 0.6]
                    )
                )
            grid = [basis_grid(x, order) for x in c]
            bounds = [(t[k], t[k + 1]) for t, k in zip(cuts, [iu, iv, iz])]
            P = product3(*(lift(t, g, *b) for t, g, b in zip(seq, grid, bounds))) @ raw
            P /= P[0, 3]
            assert min(P[:, 3]) > 0
            yield P, grid, p["id"], bounds


def assembly(body, level, order):
    charts = list(material(body, level, order))
    faces = defaultdict(list)
    nets = []
    from scipy.spatial import cKDTree

    raw = np.vstack([P[:, :3] / P[:, 3:] for P, *_ in charts])
    pool = cKDTree(raw)
    root = np.array([min(nb) for nb in pool.query_ball_point(raw, 1.0e-9)])
    assert np.array_equal(root[root], root)
    k = 0
    for i, (P, g, tag, b) in enumerate(charts):
        shape = tuple(len(a[-1].c) for a in g)
        H = P.reshape(*shape, 4)
        nodes = raw[root[k : k + len(P)]].reshape(*shape, 3)
        k += len(P)
        nets.append((H, nodes))
        for axis, end in product(range(3), (0, -1)):
            corners = nodes.take(end, axis)[
                :: nodes.take(end, axis).shape[0] - 1,
                :: nodes.take(end, axis).shape[1] - 1,
            ]
            faces[tuple(sorted(map(tuple, corners.reshape(-1, 3))))].append(
                (i, axis, end)
            )
    assert max(map(len, faces.values())) == 2
    reg = {}

    def idof(x):
        return reg.setdefault(tuple(x), len(reg))

    # Two coplanar traces can have the same physical coordinates but
    # differ by a linear gauge. Use a common quadratic polynomial numerator
    # in the physical affine parameter and multiply by the local weight.
    special = defaultdict(list)
    touched = 0
    for entries in faces.values():
        if len(entries) == 1:
            continue

        def signature(e):
            i, axis, end = e
            H, x = nets[i]
            return sorted(
                (tuple(c), round(w / np.mean(H[..., 3].take(end, axis)), 8))
                for c, w in zip(
                    x.take(end, axis).reshape(-1, 3), H[..., 3].take(end, axis).ravel()
                )
            )

        if all(
            a == b and abs(c - d) < 1e-6
            for (a, c), (b, d) in zip(*map(signature, entries), strict=True)
        ):
            continue
        touched += 1
        for i, axis, end in entries:
            assert axis != 2
            special[i].append((axis, end))
    ops = []
    for i, (H, x) in enumerate(nets):
        shape = H.shape[:-1]
        M = np.empty(shape, dtype=object)
        for ax, s in special[i]:
            for t in range(shape[2]):
                key = (s, slice(None), t) if ax == 0 else (slice(None), s, t)
                row = H[key]
                a, b = row[[0, -1], 3]
                # Retain this common trace under local knot insertion. Work
                # in homogeneous coordinates before dividing by the new weights.
                u, v = x[key][[0, -1]]
                m = idof(((u + v) / 2).round(8))
                poly = BSpline(
                    [0.0] * 4 + [1.0] * 4,
                    np.array(
                        [
                            [a, 0, 0],
                            [b / 3, 2 * a / 3, 0],
                            [0, 2 * b / 3, a / 3],
                            [0, 0, b],
                        ]
                    ),
                    3,
                )
                for knot in charts[i][1][1 - ax][-1].t[4:-4]:
                    poly = poly.insert_knot(knot)
                denom = poly.c.sum(1)
                assert np.allclose(row[:, 3], denom, atol=1e-10, rtol=1e-10)
                indices = (idof(u), m, idof(v))
                for j in range(1, len(row) - 1):
                    M[key][j] = {
                        idx: value / denom[j]
                        for idx, value in zip(indices, poly.c[j])
                        if value
                    }
        for j in np.ndindex(*shape):
            if M[j] is None:
                M[j] = {idof(x[j]): 1.0}
        ids = np.array(sorted({j for row in M.flat for j in row}))
        T = np.zeros((M.size, len(ids)))
        for k, r in enumerate(M.flat):
            for j, w in r.items():
                T[k, np.searchsorted(ids, j)] = w
        ops.append((ids, T))
    print(
        "cells",
        len(charts),
        "interfaces",
        sum(len(v) == 2 for v in faces.values()),
        "gauge",
        touched,
        "nodes",
        len(reg),
        flush=True,
    )
    return charts, ops, faces, np.array(list(reg))


def stiffness(P, g, T, mat):
    # Batch quadrature on the largest strips.
    if len(g[0][1]) > 5 and len(P) > 300:
        parts = []
        for start in range(0, len(g[0][1]), 5):
            f, N, D, w, bs = g[0]
            cut = slice(start, start + 5)
            parts.append(
                stiffness(P, [(f, N[cut], D[cut], w[cut], bs), *g[1:]], T, mat)
            )
        return (
            sum(k for k, _, _ in parts),
            min(j for _, j, _ in parts),
            sum(v for _, _, v in parts),
        )
    lam, mu = mat
    N, D, W = forms(g)
    X, J, A, dA = evaluate(P, N, D)
    det = np.linalg.det(J)
    assert min(det) > 0
    W *= det
    grad = np.linalg.inv(J) @ dA
    assert np.max(abs(grad @ (P[:, :3] / P[:, 3:]) - np.eye(3))) < 1e-8
    B = (grad * np.sqrt(W[:, None, None])).transpose(0, 2, 1).reshape(len(W), -1)
    C = (B.T @ B).reshape(len(P), 3, len(P), 3)
    K = lam * C + mu * C.transpose(0, 3, 2, 1)
    H = np.trace(C, axis1=1, axis2=3)
    for i in range(3):
        K[:, i, :, i] += mu * H
    if len(P) == T.shape[1]:
        assert np.all(T.max(axis=0) == 1.0)
        perm = T.argmax(axis=0)
        K = K[perm, :, :, :][:, :, perm, :]
    else:
        C = np.kron(T, np.eye(3))
        K = C.T @ K.reshape(C.shape[0], -1) @ C
    return K, min(det), sum(W)


def system(body, level, order, E, nu):
    mu = E / (2 * (1 + nu))
    lam = 2 * mu * nu / (1 - 2 * nu)
    charts, ops, faces, pos = assembly(body, level, order)
    n = 3 * len(pos)
    rhs = np.zeros(n)
    fixed = set()
    area = volume = 0
    incident = set()
    jac = np.inf
    trip = []
    # Restrict the actual surviving wall of the original selected feature.
    for f in body["boundary_regions"]:
        if (
            f["lineage"].get("operation_id") == "feature-3"
            and f["lineage"]["role"] == "pocket_wall"
        ):
            reg = f["region"]
            incident.add((reg["parent"], knots(reg["domain"][1])[0]))
    assert incident
    assert np.allclose(pos.min(0), 0) and np.allclose(pos.max(0), [80, 50, 10])
    for i, ((P, g, tag, b), (ids, T)) in enumerate(zip(charts, ops)):
        shape = tuple(len(a[-1].c) for a in g)
        H = P.reshape(*shape, 4)
        assert np.max(abs(T @ pos[ids] - P[:, :3] / P[:, 3:4])) < 5e-8
        if (tag, b[2][0]) in incident:
            fixed.update(ids[np.any(T.reshape(*shape, -1)[:, -1, :, :], axis=(0, 1))])
        if np.allclose(H[:, 0, :, 0], 80 * H[:, 0, :, 3]):
            N, D, W = forms(g, 0)
            X, J, A, _ = evaluate(P, N, D)
            assert abs(X[:, 0] - 80).max() < 1e-8
            da = np.linalg.norm(np.cross(J[:, 0], J[:, 2]), axis=1) * W
            rhs[3 * ids] -= T.T @ (A.T @ da)
            area += sum(da)
        K, j, v = stiffness(P, g, T, (lam, mu))
        volume += v
        jac = min(j, jac)
        dof = (ids[:, None] * 3 + np.arange(3)).ravel().astype(np.int32)
        trip.append((K.ravel(), np.repeat(dof, len(dof)), np.tile(dof, len(dof))))
    assert abs(area - 500) < 1e-4 and abs(volume - 37748.07794213543) < 0.01, (
        area,
        volume,
    )
    data, i, j = map(np.concatenate, zip(*trip))
    del trip
    mat = sparse.coo_matrix((data, (i, j)), shape=(n, n)).tocsr()
    print("assembled", n, volume, area, jac, len(fixed), flush=True)
    return charts, ops, faces, pos, mat, rhs, fixed, volume


def solution(mat, rhs, fixed):
    free = np.flatnonzero(np.repeat([i not in fixed for i in range(len(rhs) // 3)], 3))
    A = sparse.tril(mat[free][:, free]).tocoo()
    print("factor", len(free), A.nnz, flush=True)
    v = matrix(rhs[free])
    cholmod.linsolve(spmatrix(A.data, A.row, A.col, size=A.shape), v)
    u = np.zeros_like(rhs)
    u[free] = np.asarray(v).ravel()
    residual = mat @ u - rhs
    assert np.linalg.norm(residual[free]) / np.linalg.norm(rhs) < 1e-7
    return u.reshape(-1, 3), dict(
        free=len(free),
        force=rhs.reshape(-1, 3).sum(0).tolist(),
        reactions=residual.reshape(-1, 3).sum(0).tolist(),
        energy=0.5 * (u @ rhs),
    )


def stitched(charts, ops, faces, pos):
    # Compare complete reference traces on each interface, in coordinates
    # and in independent scalar basis functions. Knot spans match after
    # splitting. Seven stations per span for cleared degree-six products.
    max_basis = gap = 0.0
    paired = 0
    for entries in faces.values():
        if len(entries) != 2:
            continue
        side = []
        for i, axis, end in entries:
            P, g, tag, b = charts[i]
            ids, T = ops[i]
            ts = []
            for j, grid in enumerate(g):
                if j == axis:
                    ts.append([float(-end)])
                else:
                    k = np.unique(grid[-1].t)
                    ts.append(
                        np.concatenate(
                            [np.linspace(lo, hi, 7) for lo, hi in zip(k, k[1:])]
                        )
                    )
            N = product3(*(gg[-1](s) for gg, s in zip(g, ts)))
            S = N * P[:, 3]
            S /= S.sum(1, keepdims=True)
            L = S @ T
            X = N @ P
            X = X[:, :3] / X[:, 3:4]
            assert np.max(abs(X - L @ pos[ids])) < 5e-8
            used = np.flatnonzero(np.max(abs(L), axis=0) > 1e-14)
            side.append((X, ids[used], L[:, used]))
        X, a, M = side[0]
        Y, b, N = side[1]
        assert np.array_equal(a, b) and X.shape == Y.shape, (
            entries,
            len(a),
            len(b),
            X.shape,
            Y.shape,
        )
        from scipy.spatial import cKDTree

        dist, order = cKDTree(Y).query(X)
        gap = max(gap, dist.max())
        max_basis = max(max_basis, np.max(abs(M - N[order])))
        paired += 1
    assert max_basis < 1e-9 and gap < 1e-9
    return dict(paired=paired, gap=float(gap), basis=float(max_basis))


def run(level, order):
    body = json.load(open("compact.body.json"))
    E, nu = 70000, 0.33
    charts, ops, faces, pos, mat, rhs, fixed, volume = system(body, level, order, E, nu)
    audit = stitched(charts, ops, faces, pos)
    assert audit["paired"] == 210 and len(charts) == 110
    print(audit, flush=True)
    for label, clamp in [
        ("remote", set(np.where(abs(pos[:, 0]) < 1e-10)[0])),
        ("side", fixed),
    ]:
        u, report = solution(mat, rhs, clamp)
        name = f"new-{label}-{level}-q{order}"
        report.update(volume=volume, audit=audit, charts=len(charts))
        v = np.vstack([T @ u[ids] for ids, T in ops])
        start = 0
        atlas = []
        for P, g, tag, b in charts:
            atlas.append((P, np.arange(start, start + len(P)), g, tag))
            start += len(P)

        def read(pt):
            return point(atlas, v, pt, E, nu)["values"]

        report["corner"] = np.linalg.norm(read([80.0, 0.0, 0.0])[0]["u"])
        for key, x in [
            ("floor", [54.2, 25.0, 4.0]),
            ("old", [20.0, 20.0, 4.0]),
            ("limit", [20.0, 20.0, 5.0]),
        ]:
            report[key] = [w["vm"] for w in read(x)]
        print(name, report, flush=True)
        Path(name + ".json").write_text(json.dumps(report, indent=2))
        np.savez_compressed(name + ".npz", v=v)


if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]))
