"""Tensor a shared planar spline field with occupied height intervals."""

from itertools import product
import numpy as np
from scipy import sparse as sp
import column_field as cf
from space import plan, cells, axis


def rule(breaks, q):
    g, w = cf.gauss(q)
    return np.concatenate(
        [a + (b - a) * g for a, b in cf.pairs(sorted(breaks))]
    ), np.concatenate([(b - a) * w for a, b in cf.pairs(sorted(breaks))])


def wall(e, t, patches):
    p = patches[e.cell]
    v = np.full_like(t, e.t)
    a, b = (v, t) if e.d == 0 else (t, v)
    return p.ids, p.evaluate(a, b)[2][2]


def continuity(traces, patches):
    worst = 0.0
    checked = 0
    for e, links in traces.links.items():
        for f, s, c, lo, hi in links:
            for seg in e.segments:
                x = e.a + (e.b - e.a) * seg.a
                y = e.a + (e.b - e.a) * seg.b
                if x < lo or y > hi:
                    continue
                a = np.array([float(e.local(t)) for t in cf.stations(x, y, 10)])
                b = np.array([float(f.local(s * t + c)) for t in cf.stations(x, y, 10)])
                i, A = wall(e, a, patches)
                j, B = wall(f, b, patches)
                ids = np.union1d(i, j)
                diff = np.zeros((len(a), len(ids)))
                diff[:, np.searchsorted(ids, i)] = A
                diff[:, np.searchsorted(ids, j)] -= B
                worst = max(worst, float(abs(diff).max()))
                checked += 1
    assert checked > 0 and worst < 1e-8
    return worst, checked


def plane(e, xy, bed, load):
    (u, a), (v, b) = [rule(z, 6) for z in e.breaks]
    x = np.repeat(u, len(v))
    y = np.tile(v, len(u))
    weight = np.kron(a, b)
    n = len(e.ids)
    mat = np.zeros((10, n, n))
    force = np.zeros(n)
    area = 0.0
    error = 0.0
    affine = np.column_stack([xy[e.ids], np.ones(n)])
    for chunk in np.array_split(np.arange(len(x)), int(np.ceil(len(x) / 1024))):
        P, J, B = e.evaluate(x[chunk], y[chunk])
        w = weight[chunk] * J
        area += w.sum()
        for d, row in enumerate(B):
            target = np.eye(3)[d] if d < 2 else np.column_stack([P, np.ones(len(P))])
            error = max(error, float(abs(row @ affine - target).max()))
        for i, j in product(range(3), repeat=2):
            mat[3 * i + j] += (B[i].T * w) @ B[j]
        mat[9] += (B[2].T * (w * bed(P))) @ B[2]
        force += B[2].T @ (w * load(P))
    assert error < 1e-8
    return mat, force, area, error


def axial(a, b, n):
    L = b - a
    bs, g, inv = axis(n)
    t, w = rule(np.linspace(0, 1, n + 1), 4)
    B, D = bs(t), bs(t, 1) / L
    # Tensor with the planar affine identities to reproduce x*z^2.
    Z = a + g * L
    C = inv @ np.column_stack([np.ones(len(g)), Z, Z**2])
    z = a + L * t
    target = np.column_stack([np.ones(len(t)), z, z**2])
    deriv = np.column_stack([np.zeros(len(t)), np.ones(len(t)), 2 * z])
    err = max(abs(B @ C - target).max(), abs(D @ C - deriv).max())
    assert err < 1e-8
    H = [B, B, D]
    M = {
        (i, j): sp.csr_matrix((H[i].T * (w * L)) @ H[j])
        for i, j in product(range(3), repeat=2)
    }
    return M, B.T @ (w * L), float(err)


def integrate(slab, xy, planar, bed_force):
    a, b, first, n = slab
    N = len(xy)
    active = [p for p in planar if p.c.z[0] <= a and b <= p.c.z[1]]
    i = np.concatenate([np.repeat(p.ids, len(p.ids)) for p in active])
    j = np.concatenate([np.tile(p.ids, len(p.ids)) for p in active])
    A = []
    for d in range(10):
        data = np.concatenate([planar[p][0][d].ravel() for p in active])
        m = sp.coo_matrix((data, (i, j)), shape=(N, N)).tocsr()
        m.eliminate_zeros()
        A.append(m)
    H, F, err = axial(float(a), float(b), n)

    def term(i, j):
        return sp.kron(H[i, j], A[3 * i + j], format="csr")

    lap = cf.MU * sum(term(i, i) for i in range(3)) + sp.kron(
        H[0, 0], A[9], format="csr"
    )
    parts = []
    for i in range(3):
        row = []
        for j in range(3):
            block = cf.LAM * term(i, j) + cf.MU * term(j, i)
            if i == j:
                block += lap
            row.append(block)
        parts.append(row)
    line = np.zeros(N)
    for p in active:
        line[p.ids] += planar[p][1]
    bed_force[first * N : (first + len(F)) * N] -= np.kron(F, line)
    volume = float(b - a) * sum(planar[p][2] for p in active)
    return sp.bmat(parts, format="coo"), volume, err


def assemble(patches, xy, h, bounds):
    bed, load = cf.load_case(bounds[:, None])
    planar = {p: plane(p, xy, bed, load) for p in patches.values()}
    affine = max(item[-1] for item in planar.values())
    levels = sorted({z for p in patches for z in p.z})
    slabs = []
    first = 0
    for a, b in cf.pairs(levels):
        n = cells(float(b - a), h)
        slabs.append((a, b, first, n))
        first += n + 2
    N = len(xy)
    total = N * (first + 1)
    f = np.zeros((3, total))
    K = sp.csr_matrix((3 * total, 3 * total))
    volume = err = 0.0
    for slab in slabs:
        A, V, delta = integrate(slab, xy, planar, f[2])
        size = A.shape[0] // 3

        def to_global(idx):
            return (idx // size) * total + slab[2] * N + idx % size

        K += sp.coo_matrix(
            (A.data, (to_global(A.row), to_global(A.col))), shape=K.shape
        ).tocsr()
        volume += V
        err = max(err, delta)
    used = np.flatnonzero(np.diff(K.indptr))
    assert len(used) % 3 == 0 and np.array_equal(
        used.reshape(3, -1) - total * np.arange(3)[:, None],
        np.tile(used[: len(used) // 3], (3, 1)),
    )
    return (
        K[used][:, used],
        f.ravel()[used],
        used,
        f.size,
        slabs,
        dict(affine=affine, axial=err, volume=volume),
    )


def samples(patches, slabs, xy, sol, q):
    U = []
    S = []
    for (pid, u, v), pt in zip(q["coords"], q["P"], strict=True):
        t = np.array([u, v], float)
        (e,) = [
            p
            for c, p in patches.items()
            if c.pid == pid
            and all(float(a) < x < float(b) for (a, b), x in zip(c.box, t))
        ]
        r = [np.array([(x - float(a)) / float(b - a)]) for (a, b), x in zip(e.c.box, t)]
        P, _, (x, y, basis) = e.evaluate(*r)
        assert abs(P[0] - pt[:2]).max() < 1e-8
        a, b, offset, n = next(s for s in slabs if s[0] <= pt[2] <= s[1])
        bs = axis(n)[0]
        z = (pt[2] - float(a)) / float(b - a)
        ids = (offset + np.arange(n + 3))[:, None] * len(xy) + e.ids[None, :]
        data = sol[:, ids]
        value = data.transpose(0, 2, 1) @ bs(z)
        dz = data.transpose(0, 2, 1) @ bs(z, 1) / float(b - a)
        G = np.column_stack([value @ x[0], value @ y[0], dz @ basis[0]])
        U.append(value @ basis[0])
        S.append(cf.MU * (G + G.T) + cf.LAM * np.trace(G) * np.eye(3))
    return dict(P=q["P"], U=np.array(U), S=np.array(S))


def nonlinear(patches, slabs, xy, total, q):
    # Independent physical field (xz², yz², 0). Check the full stress tensor too.
    coeff = np.zeros((3, total))
    for a, b, first, n in slabs:
        _, g, inv = axis(n)
        z2 = inv @ (float(a) + float(b - a) * g) ** 2
        for d in (0, 1):
            coeff[d, first * len(xy) : (first + n + 3) * len(xy)] = np.kron(
                z2, xy[:, d]
            )
    test = samples(patches, slabs, xy, coeff, q)
    x, y, z = test["P"].T
    values = np.column_stack([x * z * z, y * z * z, 0 * z])
    grad = np.zeros((len(z), 3, 3))
    grad[:, 0, 0] = grad[:, 1, 1] = z * z
    grad[:, 0, 2] = 2 * x * z
    grad[:, 1, 2] = 2 * y * z
    stress = cf.MU * (grad + grad.transpose(0, 2, 1)) + cf.LAM * (2 * z * z)[
        :, None, None
    ] * np.eye(3)
    err = max(
        abs(test[k] - target).max() / max(1.0, abs(target).max())
        for k, target in (("U", values), ("S", stress))
    )
    assert err < 1e-8
    return float(err)


def compare(body, h, q, solve):
    traces, patches, xy = plan(body, h)
    jump, checks = continuity(traces, patches)
    K, f, ids, size, slabs, out = assemble(patches, xy, h, q["bounds"])
    out["nonlinear"] = nonlinear(patches, slabs, xy, size // 3, q)
    y, stats = solve(K, f)
    sol = np.zeros(size)
    sol[ids] = y
    out.update(
        stats,
        jump=jump,
        checks=checks,
        shared=traces.shared,
        gauges=traces.gauges,
        spans=len(patches),
        single=sum(n == 1 for p in patches.values() for n in p.ns),
    )
    return out, samples(patches, slabs, xy, sol.reshape(3, -1), q)
