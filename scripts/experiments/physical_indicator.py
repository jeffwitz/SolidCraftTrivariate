"""Equilibrium indicators on physical Q2 cells and THB leaves, not upper error bounds."""

from itertools import product
import numpy as np
import physical_grid as pg
import physical_thb as mech
from physical_thb_integration import locate_leaf


def divergence_matrix(h, mat):
    """Map 27 local spline vectors to Q2 power coefficients of div(sigma)."""
    v = np.array([[0.5, 0.5, 0], [-1.0, 1.0, 0], [0.5, -1.0, 0.5]])
    d = np.array([v[1], 2 * v[2], np.zeros(3)])
    dd = np.array([2 * v[2], np.zeros(3), np.zeros(3)])
    mu = mat["young_mpa"] / (2 * (1 + mat["poisson"]))
    a = np.zeros((27, 3, 27, 3))
    for i, j in product(range(3), repeat=2):
        terms = [(v, d, dd)[(i == k) + (j == k)] for k in range(3)]
        op = np.kron(np.kron(*terms[:2]), terms[2]) / (h[i] * h[j])
        a[:, i, :, j] += op * mu / (1 - 2 * mat["poisson"])
        if i == j:
            for k in range(3):
                a[:, k, :, k] += mu * op
    return a.reshape(81, 81)


def volume_residual(coefficients, h, m, mat):
    # A product of two second derivatives uses existing moments through Q4.
    c = (coefficients.reshape(len(m), 81) @ divergence_matrix(h, mat).T).reshape(
        -1, 27, 3
    )
    idx = (pg.OFF[:, None] + pg.OFF) @ np.array([25, 5, 1])
    v = np.empty(len(c))
    for i in range(0, len(v), 512):
        sl = slice(i, i + 512)
        v[sl] = np.einsum("nik,njk,nij->n", c[sl], c[sl], m[sl][:, idx], optimize=True)
    return np.maximum(v, 0) * min(h) ** 2


def skin(body, cells, job, frame):
    """Fixed Gauss stations on each natural face for paired field changes."""
    clamp = job["supports"][0]["select"]["feature"]
    load = job["loads"][0]
    tags = sorted({b["feature"] for b in body["boundary_regions"]} - {clamp})
    records = []
    for tag in tags:
        target = load["vector_mpa"] if tag == load["select"]["feature"] else np.zeros(3)
        for c, k, t in pg.boundary(body, cells, tag):
            net = np.asarray(c["field_xyz"])
            hull = net.reshape(*(np.array(c["field_degrees"]) + 1), 3)
            face = np.take(hull, -t, axis=k)
            rules = []
            for i in range(2):
                size = np.linalg.norm(np.diff(face, axis=i), axis=2).sum(axis=i).max()
                rules.append(pg.gauss(max(1, int(np.ceil(size / min(frame["h"])))), 5))
            rules.insert(k, (np.array([float(t)]), np.ones(1)))
            v, _, jac = pg.basis(c, pg.grid(*[x for x, w in rules]))
            n = (2 * t - 1) * np.cross(jac[:, :, (k + 1) % 3], jac[:, :, (k + 2) % 3])
            length = np.linalg.norm(n, axis=1)
            if not np.all(length > 0):
                raise ValueError("invalid natural face")
            w = np.prod(pg.grid(*[w for x, w in rules]), axis=1) * length
            records.append(
                np.column_stack(
                    (v @ net, n / length[:, None], w, np.broadcast_to(target, n.shape))
                )
            )
    return np.vstack(records)


def leaf_rows(frame, lay, x):
    """Cartesian cells in the same level-major order as the volume moments."""
    if lay is None:
        ijk, _ = pg.locate(frame, x)
        return np.ravel_multi_index(ijk.T, frame["n"]), min(frame["h"])
    level, row, _ = locate_leaf(frame, lay, x)
    # Transverse lookup indexes columns. Moment rows include the axial index.
    offsets = np.cumsum([0, *map(len, lay["rows"])])
    sizes = [min(mech.local_frame(frame, d, lay.get("scales"))["h"])
             for d in range(len(lay["rows"]))]
    return offsets[level] + row, np.asarray(sizes)[level]


def estimate_uniform(frame, moments, sol, probes, mat):
    n = frame["n"]
    cells = np.indices(n).reshape(3, -1).T
    coef = np.asarray(sol["coefficients"])
    volume = volume_residual(coef[pg.indices(cells, n)], frame["h"], moments, mat)
    model = dict(sol, coefficients=coef)
    return _finish(frame, None, volume, sol, probes, mat, lambda x, m: pg.field(model, x, m))


def estimate(frame, masks, lay, moments, sol, probes, mat):
    transforms, _ = mech.transform(frame, masks, lay)
    coef = np.asarray(sol["coefficients"])
    vol = []
    for depth, ((op, ids), m) in enumerate(zip(transforms, moments, strict=True)):
        h = mech.local_frame(frame, depth, lay.get("scales"))["h"]
        vol.append(volume_residual((op @ coef)[ids], h, m, mat))
    return _finish(frame, lay, np.concatenate(vol), sol, probes, mat, mech.evaluator(sol))


def _finish(frame, lay, volume, sol, probes, mat, sample):
    x, n, w, load = probes[:, :3], probes[:, 3:6], probes[:, 6], probes[:, 7:]
    uv, sv = zip(*(sample(a, mat) for a in np.array_split(x, 1 + len(x) // 10000)))
    u, s = np.vstack(uv), np.vstack(sv)
    row, size = leaf_rows(frame, lay, x)
    diff = np.einsum("nij,nj->ni", s, n) - load
    traction = np.bincount(
        row, weights=w * size * (diff * diff).sum(1), minlength=len(volume)
    )
    total = volume + traction
    norm = 2 * mat["young_mpa"] * sol["strain_energy_n_mm"]
    if not np.isfinite(norm) or norm <= 0 or not np.isfinite(total).all() or np.any(total < 0):
        raise ValueError("invalid mechanical indicator")
    log = dict(
        volume_squared=float(volume.sum()),
        natural_squared=float(traction.sum()),
        indicator=float(np.sqrt(total.sum() / norm)),
    )
    if not np.isfinite(list(log.values())).all():
        raise ValueError("nonfinite mechanical indicator")
    # Keep only this solution's contributions. The adaptive log is extended
    # independently and rejected proposals must never overwrite these values.
    sol["equilibrium_indicator"] = log.copy()
    sol["equilibrium_leaf"] = np.sqrt(total / norm).tolist()
    return total, (u, s), log


def sampler(sol):
    """Sample a leaf contribution at a physical point, without interpolating."""
    if "thb" in sol:
        frame, _, lay = mech.layout(sol)
        count = sum(map(len, lay["rows"]))
    else:
        frame = {k: np.asarray(v) for k, v in sol["frame"].items()}
        lay = None
        count = np.prod(frame["n"])
    eta = np.asarray(sol["equilibrium_leaf"], dtype=float)
    value = sol["equilibrium_indicator"]["indicator"]
    if (eta.shape != (count,) or not np.isfinite(eta).all() or np.any(eta < 0)
            or not np.isfinite(value) or value < 0
            or not np.isclose(np.linalg.norm(eta), value, atol=0,
                              rtol=np.finfo(float).eps * max(1, count))):
        raise ValueError("invalid equilibrium contributions")

    def evaluate(cell, xi):
        xyz = pg.basis(cell, xi)[0] @ np.asarray(cell["field_xyz"])
        return eta[leaf_rows(frame, lay, xyz)[0]]

    return evaluate


def bulk_mark(eta, theta=0.5):
    """Same bulk rule as AdaptiveResidual.bulk_mark, ties by flat leaf index."""
    if not 0 < theta <= 1 or not np.isfinite(eta).all() or np.any(eta < 0):
        raise ValueError("invalid bulk marking")
    order = np.argsort(-eta, kind="stable")
    if not len(order) or not eta[order[0]]:
        return order[:0]
    cumulative = np.cumsum(eta[order])
    return order[: 1 + np.searchsorted(cumulative, theta * cumulative[-1])]
