"""Independent rectangular Q2 axisymmetric reference with a clamped base."""

from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from controls import CASES


def q2(t):
    return np.array([2 * t * t - 3 * t + 1, 4 * t * (1 - t), 2 * t * t - t]), np.array(
        [4 * t - 3, 4 - 8 * t, 4 * t - 1]
    )


def cuts(lo, corner, hi, n):
    t = (np.arange(n + 1) / n) ** 2
    return np.r_[corner - (corner - lo) * t[:0:-1], corner + (hi - corner) * t]


def assemble(r, z, n):
    # The upper inside quadrant is void. Node ordering is radius, then height.
    i, j = np.indices((2 * n, 2 * n))
    keep = (i >= n) | (j < n)
    i, j = i[keep], j[keep]
    offsets = np.arange(3)
    ix = (
        (2 * i[:, None, None] + offsets[None, :, None]) * (4 * n + 1)
        + 2 * j[:, None, None]
        + offsets
    )
    tags, conn = np.unique(ix, return_inverse=True)
    conn = conn.reshape(-1, 9)
    dr, dz = np.diff(r)[i], np.diff(z)[j]
    local = np.zeros((len(i), 18, 18))
    load = np.zeros((len(i), 18))
    E, nu = 210000.0, 0.3
    mu = E / (2 * (1 + nu))
    C = np.diag([2 * mu, 2 * mu, 2 * mu, mu])
    C[:3, :3] += 2 * mu * nu / (1 - 2 * nu)
    x, w = np.polynomial.legendre.leggauss(5)
    rule = list(zip((x + 1) / 2, w / 2))
    for u, wu in rule:
        a, da = q2(u)
        rho = r[i] + dr * u
        area = 2 * np.pi * rho * dr * wu
        load[:, 1::2] -= (area * ((i < n) & (j == n - 1)))[:, None] * np.kron(
            a, q2(1.0)[0]
        )
        for v, wv in rule:
            b, db = q2(v)
            B = np.zeros((len(i), 4, 18))
            B[:, 0, ::2] = np.kron(da, b) / dr[:, None]
            B[:, 1, 1::2] = np.kron(a, db) / dz[:, None]
            B[:, 2, ::2] = np.kron(a, b) / rho[:, None]
            B[:, 3, ::2] = B[:, 1, 1::2]
            B[:, 3, 1::2] = B[:, 0, ::2]
            local += (B.transpose(0, 2, 1) @ C @ B) * (area * dz * wv)[:, None, None]
    ids = (2 * conn[:, :, None] + [0, 1]).reshape(-1, 18)
    K = sparse.coo_matrix(
        (local.ravel(), (ids.repeat(18, axis=1).ravel(), np.tile(ids, (1, 18)).ravel()))
    ).tocsr()
    f = np.bincount(ids.ravel(), weights=load.ravel())
    assert np.isclose(-f.sum(), np.pi * (r[n] ** 2 - r[0] ** 2), rtol=1e-12)
    fixed = np.repeat(tags % (4 * n + 1) == 0, 2)
    U = np.zeros_like(f)
    U[~fixed] = spsolve(K[~fixed][:, ~fixed], f[~fixed])
    residual = K @ U - f
    assert np.linalg.norm(residual[~fixed]) < 1e-8 * np.linalg.norm(f)
    assert abs(residual[1::2].sum() + f.sum()) < 1e-8 * abs(f.sum())
    values = np.zeros(((4 * n + 1) ** 2, 2))
    values[tags] = U.reshape(-1, 2)
    return U @ f / 2, values.reshape(4 * n + 1, 4 * n + 1, 2)


def run(out, args, n):
    outer, inner, seat, total, level = args
    r = cuts(inner, seat, outer, n)
    z = cuts(0, level, total, n)
    energy, U = assemble(r, z, n)
    np.savez_compressed(out / f"axis-{n}.npz", energy=energy, r=r, z=z, U=U)
    print(out.name, n, energy, flush=True)


def reference(out, n, P):
    with np.load(out / f"axis-{n}.npz") as a:
        r, z, U = a["r"], a["z"], a["U"]
        result = []
        for x, y, height in P:
            rho = np.hypot(x, y)
            i, j = np.searchsorted(r, rho) - 1, np.searchsorted(z, height) - 1
            assert 0 <= i < 2 * n and 0 <= j < 2 * n and (i >= n or j < n)
            b = q2((rho - r[i]) / (r[i + 1] - r[i]))[0]
            c = q2((height - z[j]) / (z[j + 1] - z[j]))[0]
            radial, axial = np.einsum(
                "i,j,ijk->k", b, c, U[2 * i : 2 * i + 3, 2 * j : 2 * j + 3]
            )
            result.append([radial * x / rho, radial * y / rho, axial])
        return float(a["energy"]), np.asarray(result)


if __name__ == "__main__":
    for name, args in CASES.items():
        for n in (16, 32):
            run(Path(sys.argv[1]) / name, args, n)
