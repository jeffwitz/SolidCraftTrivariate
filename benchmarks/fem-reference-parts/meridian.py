"""Independent, axisymmetric Q2 displacement check of the stepped shaft.

No solid history reader, mesher, spline evaluator, stress projection or
matrix assembly is shared with the two replayed codes. Coordinates are
(r,z) in mm. Each patch has a known, exact physical coordinate map.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import interior
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

E, NU, LOAD = 210000.0, 0.3, 100.0
STATION = math.degrees(math.atan2(3.0, 4.0))


def angles():
    return sorted(
        set(range(91))
        | {STATION + sign * h for sign in (-1, 1) for h in (0.1, 0.01, 0.001)}
    )


def quad(s):
    return np.stack(
        (2 * s * s - 3 * s + 1, 4 * s * (1 - s), 2 * s * s - s), -1
    ), np.stack((4 * s - 3, 4 - 8 * s, 4 * s - 1), -1)


def grade(s, flag):
    if flag:
        return s * (0.1 + 0.9 * s), 0.1 + 1.8 * s
    return s, np.ones_like(s)


def rectangle(r, z, dr, dz, near_r=False, near_z=False):
    def mapping(u, v):
        x, xu = grade(u, near_r)
        y, yv = grade(v, near_z)
        return r + dr * x, z + dz * y, dr * xu, 0.0, 0.0, dz * yv

    return mapping


def band(u, v):
    # The free arc r=30-5 cos(a), z=105-5 sin(a) is v=0.
    a = np.pi / 2 * u
    c, s = np.cos(a), np.sin(a)
    k = 5 * (1 + v)
    return (
        30 - k * c,
        105 - k * s,
        k * s * np.pi / 2,
        -5 * c,
        -k * c * np.pi / 2,
        -5 * s,
    )


def transition(u, v):
    # Radius 10 to the two straight sides of the square. A mesh line is
    # mandatory at u=1/2, where the derivative of the far edge changes.
    c, s = 10 * np.cos(np.pi / 2 * u), 10 * np.sin(np.pi / 2 * u)
    r = np.maximum(10 + 40 * (u - 0.5), 10)
    z = np.maximum(105 - 40 * u, 85)
    return (
        (30 - c) * (1 - v) + r * v,
        (105 - s) * (1 - v) + z * v,
        (1 - v) * s * np.pi / 2 + v * 40 * (u > 0.5),
        r - (30 - c),
        -(1 - v) * c * np.pi / 2 - v * 40 * (u < 0.5),
        z - (105 - s),
    )


def geometry(n, straight):
    if straight:
        return [(n, n, rectangle(10, 0, 15, 200))]
    if n < 4 or n % 4:
        raise ValueError("use a multiple of four")
    h, k = n // 2, n // 4
    return [
        (n, k, band),
        (n, h, transition),
        (h, 2 * n, rectangle(10, 105, 10, 95, near_z=True)),
        (k, 2 * n, rectangle(20, 105, 5, 95, near_z=True)),
        (h, h, rectangle(30, 85, 20, 10, near_r=True)),
        (h, k, rectangle(30, 95, 20, 5, near_r=True)),
        (h, n, rectangle(10, 85, 20, -85, near_z=True)),
        (h, n, rectangle(30, 85, 20, -85, near_r=True, near_z=True)),
    ]


def nodes(patch, ids):
    m, n, f = patch
    i, j = np.mgrid[0 : 2 * m + 1, 0 : 2 * n + 1]
    r, z = f(i / (2 * m), j / (2 * n))[:2]
    # Matching nodes on shared patch edges. The test geometry has
    # integer endpoints. Only trigonometric roundoff is removed here.
    nd = np.array(
        [
            ids.setdefault(x, len(ids))
            for x in zip(r.round(10).ravel(), z.round(10).ravel())
        ]
    ).reshape(i.shape)
    cells = np.stack(
        [nd[a : a + 2 * m : 2, b : b + 2 * n : 2] for a in range(3) for b in range(3)],
        axis=-1,
    ).reshape(-1, 9)
    dofs = (2 * cells[..., None] + np.arange(2)).reshape(-1, 18)
    return dofs


def kinematics(patch, i, j, x, y):
    m, n, f = patch
    r, z, ru, rv, zu, zv = f((i + x) / m, (j + y) / n)
    det = ru * zv - rv * zu
    if np.min(r) <= 0 or (np.min(det) <= 0 <= np.max(det)):
        raise ValueError("bad meridian map")
    a, da = quad(np.asarray(x))
    b, db = quad(np.asarray(y))

    def prod(a, b):
        return (a[..., :, None] * b[..., None, :]).reshape(a.shape[:-1] + (9,))

    h, hu, hv = prod(a, b), prod(da, b) * m, prod(a, db) * n

    def col(v):
        return np.asarray(v)[..., None]

    hr = (col(zv) * hu - col(zu) * hv) / col(det)
    hz = (col(ru) * hv - col(rv) * hu) / col(det)
    B = np.zeros((r.size, 4, 18))
    B[:, 0, ::2], B[:, 1, 1::2] = hr, hz
    B[:, 2, ::2] = h / col(r)
    B[:, 3, ::2], B[:, 3, 1::2] = hz, hr
    return B, 2 * np.pi * r * np.abs(det) / (m * n)


def material():
    mu = E / (2 * (1 + NU))
    D = np.diag([2 * mu, 2 * mu, 2 * mu, mu])
    D[:3, :3] += E * NU / ((1 + NU) * (1 - 2 * NU))
    return D


def stiffness(patch, q, w):
    m, n, _ = patch
    i, j = np.indices((m, n)).reshape(2, -1)
    K = np.zeros((m * n, 18, 18))
    D = material()
    volume = 0.0
    for x, wx in zip(q, w):
        for y, wy in zip(q, w):
            B, dv = kinematics(patch, i, j, x, y)
            K += (wx * wy * dv[:, None, None]) * (B.transpose((0, 2, 1)) @ (D @ B))
            volume += wx * wy * dv.sum()
    return K, volume


def system(n, order=6, straight=False):
    pts = {}
    q, w = leggauss(order)
    q, w = (q + 1) / 2, w / 2
    patches = geometry(n, straight)
    cells = [nodes(p, pts) for p in patches]
    xy = np.array(list(pts))
    N = xy.shape[0] * 2
    F = np.zeros(N)
    K = None
    volume = 0.0
    for (m, k, f), c in zip(patches, cells):
        data, dv = stiffness((m, k, f), q, w)
        volume += dv
        A = coo_matrix(
            (data.ravel(), (c.repeat(18, axis=1).ravel(), np.tile(c, (1, 18)).ravel())),
            shape=(N, N),
        ).tocsr()
        K = A if K is None else K + A
        del data, A
        if f(np.array([0]), np.array([1]))[1][0] != 200:
            continue
        ii = np.arange(m)
        for t, wt in zip(q, w):
            r, _, ru, *_ = f((ii + t) / m, 1)
            load = LOAD * 2 * np.pi * r * ru * wt / m
            np.add.at(
                F, c.reshape(m, k, 9, 2)[:, -1, 2::3, 1], load[:, None] * quad(t)[0]
            )
    if not np.isclose(F.sum(), LOAD * np.pi * (25**2 - 10**2), rtol=1.0e-11, atol=0.0):
        raise ValueError("wrong ring load")
    analytic = (
        np.pi * 200 * (25**2 - 10**2)
        if straight
        else np.pi
        * (
            100 * (50**2 + 25**2 - 2 * 10**2)
            + (30**2 + 5**2 - 25**2) * 5
            - 125 / 3
            - 60 * 25 * np.pi / 4
        )
    )
    if abs(volume / analytic - 1) > 1.0e-10:
        raise ValueError(f"volume {volume} != {analytic}")
    return xy, K, F, volume, patches, cells


def solve(xy, K, F, clamped):
    fixed = np.repeat(xy[:, 1] == 0, 2)
    if not clamped:
        fixed[::2] = False
    free = ~fixed
    U = np.zeros_like(F)
    U[free] = splu(K[free][:, free].tocsc(), permc_spec="MMD_AT_PLUS_A").solve(F[free])
    r = K @ U - F
    residual = np.linalg.norm(r[free]) / np.linalg.norm(F)
    reaction = r[1::2].sum()
    if residual > 1.0e-8 or abs(reaction / F.sum() + 1) > 1.0e-8:
        raise ValueError("poor equilibrium")
    return U, dict(
        energy=float(0.5 * F @ U),
        free=int(free.sum()),
        reaction=float(reaction),
        residual=float(residual),
    )


def straight_check():
    xy, K, F, _, _, _ = system(4, straight=True)
    U, _ = solve(xy, K, F, False)
    exact = xy * np.array([-NU, 1]) * LOAD / E
    gap = float(np.max(np.abs(U.reshape(-1, 2) - exact)))
    if gap > 1.0e-10:
        raise ValueError(f"uniaxial control failed {gap}")
    return gap


def profile(patch, cells, U, stations):
    m, n, _ = patch
    p = np.asarray(stations) * m / 90.0
    i = np.minimum(m - 1, p.astype(int))
    z = np.zeros_like(i)
    B, _ = kinematics(patch, i, z, p - i, z)
    stresses = np.einsum("ijk,ik->ij", material() @ B, U[cells[i * n]])
    # [rr, hoop, axial, r-hoop, r-axial, hoop-axial]
    return [
        [float(r), float(t), float(a), 0.0, float(h), 0.0] for r, a, t, h in stresses
    ]


def inspection(patches, cells, U):
    for w in interior.stations(STATION):
        p, i, j, x, y = interior.coordinates(patches, w)
        B, _ = kinematics(patches[p], np.array([i]), np.array([j]), x, y)
        cell = cells[p][i * patches[p][1] + j]
        rr, zz, hoop, rz = material() @ B[0] @ U[cell]
        yield dict(**w, stress=[rr, hoop, zz, 0.0, rz, 0.0])


def run(n, order):
    xy, K, F, vol, patches, cells = system(n, order)
    for clamp in (True, False):
        U, d = solve(xy, K, F, clamp)
        yield dict(
            grid=n,
            order=order,
            support="clamp" if clamp else "axial",
            volume=vol,
            angles=angles(),
            stress=profile(patches[0], cells[0], U, angles()),
            inspection=list(inspection(patches, cells, U)),
            **d,
        )


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("out", type=Path)
    opt.add_argument("--grids", type=int, nargs="+", default=[16, 32, 64])
    opt.add_argument("--order", type=int, default=6)
    args = opt.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    print("annulus max displacement error (mm)", straight_check(), flush=True)
    for n in args.grids:
        rows = list(run(n, args.order))
        with (args.out / f"axis-{n}-q{args.order}.json").open("x") as f:
            json.dump(rows, f, allow_nan=False)
        for r in rows:
            print(n, r["support"], r["free"], r["energy"], r["residual"], flush=True)
