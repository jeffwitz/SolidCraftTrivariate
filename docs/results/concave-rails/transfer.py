"""Nested rational traces on the partially covered high side."""

import json
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from cubic import assemble_grid, prolong, stiffness
from loaded import factor
from mesh import rule, quadrature, digest
from study import evaluate, vm
from slot_field import exact, sig


def longitudinal(m, graded):
    from recipe import cuts

    def both(n):
        def f(t):
            return 4 * t**3 if t <= 0.5 else 1 - 4 * (1 - t) ** 3

        return tuple((f(a), f(b)) for a, b in cuts(n))

    low = both(6) if graded else cuts(2)
    high = tuple(pair for a, b in low for pair in [(a, (a + b) / 2), ((a + b) / 2, b)])
    return (low, high), ({0: both(m // 2), 1: both(m)} if graded else None)


def nested(case, m, mode, graded=False):
    intervals, height = longitudinal(m, graded)
    elements, coords, nodes, deps = [], [], {}, {}
    sides = []
    seam = m + m // 2 + 4
    for high in (0, 1):
        weights = {}
        e, x, tags, rows, a = assemble_grid(
            case, m, 1, intervals[high], weights, height
        )
        kept = [p for p in e if (p[-1][1] == 2) == high]
        used = np.unique(np.concatenate([p[1] for p in kept]))
        ids = np.full(len(x), -1)
        ids[used] = np.arange(len(used)) + len(nodes)
        coords.extend(x[used])
        local = {}
        for (u, j, k), idx in tags.items():
            if ids[idx] >= 0:
                local[u, j, k] = nodes[u, j + high * 1000, k] = ids[idx]
        sides.append((local, weights, a))
        elements.extend((h, ids[i], *rest) for h, i, *rest in kept)
        if not high:
            for index, (p, coeff) in enumerate(rows.items()):
                if index % 2 < mode:
                    deps[ids[p]] = {ids[t]: c for t, c in coeff.items()}
    assert list(nodes.values()) == list(range(len(nodes)))
    low = intervals[0]
    knots = [0] * 4 + [float(a) for a, b in low[1:]] + [1] * 4
    op = BSpline(knots, np.eye(len(low) + 3), 3)
    for a, b in low:
        op = op.insert_knot(float((a + b) / 2))
    E = op.c
    X = np.array(coords)
    err = 0.0
    for i in range(3 if case == "end" else 2):
        for k in range(1 + (seam if i < 2 else m // 2 + 2)):
            (lo, w), (hi, v) = [
                (
                    [t[a * i + u, seam, k] for u in range(a + 1)],
                    np.array([b[i, k, u] for u in range(a + 1)]),
                )
                for t, b, a in sides
            ]
            Q = E * w / (E @ w)[:, None]
            err = max(
                err, abs(Q @ X[lo] - X[hi]).max(), abs((E @ w) / w[0] - v / v[0]).max()
            )
            for p, r in zip(hi, Q):
                d = {t: c for t, c in zip(lo, r) if c}
                assert deps.setdefault(p, d) == d
    assert err < 1e-8 and -1 not in deps
    return elements, X, nodes, deps, sides[0][2], err


def field(e, q, X, U=None):
    f = np.zeros_like(X)
    num = den = pk = 0.0
    near = np.zeros((2, 2))
    for h, ids, R, corner, _, (_, j, k, _, v, w) in e:
        G, wt = quadrature(h.reshape(4, 4, 4, 4), q, corner=corner)
        B = rule((4, 4, 4), q, None, corner)[1] * h[:, 3]
        x = h[:, :3] / h[:, 3:]
        S = exact((B / B.sum(1)[:, None]) @ x)
        if U is None:
            f[ids] += R.T @ np.einsum("q,qnj,qij->ni", wt, G, S)
            continue
        u = R @ U[ids]
        num += wt @ ((sig(u.T @ G) - S) ** 2).sum((1, 2))
        den += wt @ (S**2).sum((1, 2))
        pk = max(pk, abs(S).max())
        if corner or (
            j == 2 and v[0] == 0 and ((k == 1 and w[1] == 1) or (k == 2 and w[0] == 0))
        ):
            a = np.repeat([0.1, 0.5, 0.9], 21)
            b = np.tile(np.linspace(0, 1, 21), 3)
            for depth, d in enumerate([1e-4, 1e-6]):
                y = 1 - d * b if corner else d * b
                z = d * (1 - b) if k == 2 else 1 - d * (1 - b)
                xyz, _, s = evaluate(h, x, a, y, z, u)
                t = exact(xyz)
                near[int(not corner), depth] = max(
                    near[int(not corner), depth],
                    abs(s - t).max(),
                    abs(vm(s) - vm(t)).max(),
                )
    if U is None:
        return f.ravel()
    return dict(L2_pct=100 * np.sqrt(num / den), near_pct=(100 * near / pk).tolist())


def solve(case, m, q, graded=False):
    def src():
        return [digest(case + s) for s in (".body.json", ".step")]

    before = src()
    name = "shelf-graded" if graded else f"transfer-{case}-{m}-{q}"
    e, X, t, d, a, err = nested(case, m, 2, graded)
    K, load, vol = stiffness(e, X, q, case == "step")
    if not graded:
        rhs = field(e, q, X)
    control = {}
    for mode in [] if graded else ([0, 1, 2] if m == 8 else [2]):
        deps = d if mode == 2 else nested(case, m, mode)[3]
        P, _ = prolong("free", X, t, deps, a)
        A = (P.T @ K @ P).tocsr()
        b = P.T @ rhs
        y, c = factor(A, b)
        assert np.linalg.norm(A @ y - b) < 1e-8 * np.linalg.norm(b)
        control[mode] = field(e, q, X, (P @ y).reshape(X.shape))
        print(name, mode, control[mode], flush=True)
    label = dict(step="step", boss="side", end="end")[case]
    P, fixed = prolong(label, X, t, d, a)
    F = load.reshape(X.shape)
    full = 1
    if case == "boss":
        F[:, 0] = -F[:, 2]
        F[:, 2] = 0
        full = 4
    A = (P.T @ K @ P).tocsr()
    b = P.T @ load
    y, c = factor(A, b)
    U = (P @ y).reshape(X.shape)
    residual = np.linalg.norm(A @ y - b) / np.linalg.norm(b)
    # Condense slave forces onto their masters before extracting reactions.
    raw = (K @ U.ravel() - load).reshape(X.shape)
    for p, row in d.items():
        for j, w in row.items():
            raw[j] += w * raw[p]
        raw[p] = 0
    reaction = np.where(fixed, raw, 0)
    balance = (reaction + F).sum(0)
    moment = np.cross(X, reaction + F).sum(0)
    applied = full * np.cross(X, F).sum(0)
    if full == 4:
        balance *= [4, 0, 0]
        moment *= [0, 4, 0]
        assert abs(applied[1] - 11 * 75 * np.pi) < 1e-5
    force = full * F.sum(0)
    print(name, len(y), residual, balance, moment, force, applied, flush=True)
    assert abs(balance).max() < 1e-6 and abs(moment).max() < 1e-5 and residual < 1e-8
    assert abs(force - ([75 * np.pi, 0, 0] if full == 4 else [0, 0, -50])).max() < 1e-5
    assert src() == before
    cfg = dict(
        case=case,
        local=m,
        q=q,
        transfer=True,
        graded=graded,
        source=before,
        free=len(y),
        scalar_rows=len(d),
        cells=len(e),
        nnz=A.nnz,
        trace_error=err,
        field=control,
        force=force.tolist(),
        balance=balance.tolist(),
        moment=moment.tolist(),
        energy=full * (load @ U.ravel()) / 2,
        volume=full * vol,
        residual=residual,
        scaled_condition_estimate=c,
    )
    np.savez_compressed(name + ".npz", X=X, U=U)
    Path(name + ".json").write_text(json.dumps(cfg, indent=2))


if __name__ == "__main__":
    for case in sys.argv[1:]:
        for m, q in [(8, 6), (12, 6), (12, 9)]:
            solve(case, m, q)
