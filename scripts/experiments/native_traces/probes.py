"""Evaluate the numerical field at the original physical STEP probe sites."""

import numpy as np
from scipy.optimize import least_squares
from field import mapped, shape
from native import require
from elasticity import MU, LAM


def locate(elems, xy, above):
    candidates = []
    for e in elems:
        if above and e.cell.height <= above:
            continue
        samples = e.h[:, :, :2] / e.h[:, :, 2:]
        candidates.append((np.min(np.linalg.norm(samples - xy, axis=-1)), e))
    for _, e in sorted(candidates, key=lambda x: x[0]):

        def jet(uv):
            u, v = uv
            _, (p, a, b) = mapped(e.h, shape(np.array([u])), shape(np.array([v])))
            return p[0] - xy, np.stack((a[0], b[0]), axis=1)

        res = least_squares(
            lambda x: jet(x)[0],
            [0.5, 0.5],
            jac=lambda x: jet(x)[1],
            bounds=(-1e-8, 1 + 1e-8),
            gtol=1e-14,
            ftol=1e-14,
            xtol=1e-14,
        )
        uv = np.clip(res.x, 0, 1)
        if np.linalg.norm(jet(uv)[0]) < 1e-9:
            return e, uv
    raise ValueError(f"unlocated site {xy}")


def sample(context, u, sites):
    elems, grids, bot, top, upper = context
    values = []
    grads = []
    for x, y, z in sites:
        above = z > grids[0][-1]
        e, (a, b) = locate(elems, [x, y], grids[0][-1] if above else 0)
        _, _, (dx, dy, r) = e.evaluate(np.array([a]), np.array([b]))
        g = grids[int(above)]
        i = np.searchsorted(g, z) - 1
        require(0 <= i < len(g) - 1, "outside axial domain")
        h = g[i + 1] - g[i]
        basis, dl = shape((z - g[i]) / h)
        ix = top[:, np.searchsorted(upper, e.gids)] if above else bot[:, e.gids]
        d = u[ix[2 * i : 2 * i + 3]]

        def apply(p, q):
            return np.einsum("i,j,ijd->d", p, q[0], d)

        values.append(apply(basis, r))
        grads.append(
            np.stack([apply(basis, dx), apply(basis, dy), apply(dl / h, r)], axis=1)
        )
    g = np.array(grads)
    stress = MU * (g + g.transpose(0, 2, 1)) + LAM * np.trace(g, axis1=1, axis2=2)[
        :, None, None
    ] * np.eye(3)
    dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    vm = np.sqrt(1.5) * np.linalg.norm(dev, axis=(1, 2))
    return dict(displacement=np.asarray(values), stress=stress, vm=vm)


def compare(context, u, reference):
    sites = reference["sites"]
    require(len(sites) == 32, "probe count")
    result = sample(context, u, sites)
    rows = []
    for group, a, b in zip(
        ("arc_below", "arc_above", "crossing", "free_arc", "straight"),
        [0, 6, 12, 18, 24],
        [6, 12, 18, 24, 32],
    ):
        row = dict(group=group)
        for key, data in result.items():
            ref = np.array(reference[key][a:b])
            row[key] = float(np.linalg.norm(data[a:b] - ref) / np.linalg.norm(ref))
        rows.append(row)
    return rows
