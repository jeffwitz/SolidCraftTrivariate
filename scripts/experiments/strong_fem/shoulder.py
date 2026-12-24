"""Lateral shoulder bending with identical physical probes in each run."""

import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import root
from parts import part
from iga import solve
from trace import lag, basis1, gradient
from shoulder_grid import planes
from shoulder_fields import fields, sites


COUNTS = {"tiles": [(2, 6, 8), (4, 4, 4)], "matched": [(2, 3, 3), (3, 3, 4)]}


def locate(plane, point):
    for i, tile in enumerate(plane.tiles):
        p, q, _ = tile["d"]
        net = np.reshape(np.asarray(tile["net"], float), (p + 1, q + 1, 3))
        xy = net[:, :, :2] / net[:, :, 2:]
        if np.any((point < xy.min((0, 1))) | (point > xy.max((0, 1)))):
            continue

        def residual(uv):
            h = np.einsum("a,b,abk->k", basis1(p, uv[0]), basis1(q, uv[1]), net)
            return h[:2] - point * h[2]

        uv = root(residual, [0.5, 0.5], tol=1e-12).x
        if np.all((uv > 0) & (uv < 1)) and np.linalg.norm(residual(uv)) < 1e-8:
            return i, uv
    raise ValueError(point)


def interp(grid, u, degree=2):
    g = np.asarray(grid, float)
    i = np.searchsorted(g, u) - 1
    assert 0 <= i < len(grid) - 1
    delta = g[i + 1] - g[i]
    t = (u - g[i]) / delta
    assert 1e-9 < t < 1 - 1e-9, ("ambiguous element trace", u)
    return (
        slice(degree * i, degree * (i + 1) + 1),
        np.array(lag(t, degree)),
        gradient(t, degree) / delta,
    )


def evaluate(plane, zgrid, raw, point):
    i, (u, v) = locate(plane, point[:2])
    a, U, dU = interp(plane.grids[i][0], u, plane.degree)
    b, V, dV = interp(plane.grids[i][1], v, plane.degree)
    c, Z, dZ = interp(zgrid, point[2])
    ids = plane.ids[i][a, b].ravel()
    h = plane.nodes[ids]
    B = np.kron(U, V)
    d = np.array([np.kron(dU, V), np.kron(U, dV)])
    W = B @ h[:, 2]
    R = B * h[:, 2] / W
    dR = (d * h[:, 2] - (d @ h[:, 2:]) * R) / W
    dx, dy = np.linalg.solve(dR @ (h[:, :2] / h[:, 2:]), dR)
    vals = raw[:, c, :][:, :, ids]
    result = vals.transpose(0, 2, 1) @ Z
    return result @ R, np.column_stack((result @ dx, result @ dy, (vals @ R) @ dZ))


def sample(k, study, values):
    p, q, bot, top = study["layers"]
    nc = len(values)
    cut = (2 * len(bot) - 1) * len(p.free)
    lo = values[:, :cut].reshape(nc, -1, len(p.free))
    interface = (study["T"] @ lo[:, -1].T).T
    hi = np.concatenate(
        (interface[:, None, :], values[:, cut:].reshape(nc, -1, len(q.free))), axis=1
    )

    def lift(plane, x):
        return (plane.P @ x.reshape(-1, len(plane.free)).T).T.reshape(
            nc, x.shape[1], -1
        )

    lower = lift(p, lo)
    upper = lift(q, hi)
    out = [
        evaluate(p, bot, lower, s) if s[2] < bot[-1] else evaluate(q, top, upper, s)
        for s in sites(k)
    ]
    val, grad = map(np.array, zip(*out))
    assert np.max(abs(val[:, 3:] - sites(k))) < 1e-8
    assert np.max(abs(grad[:, 3:] - np.eye(3))) < 1e-9
    return fields(k, val[:, :3], grad[:, :3])


def run(k, route, level, mode, order):
    d = part(k)
    n, nb, nt = COUNTS[route][level]
    p, q = planes(k, route, n, mode == "both")
    lower, upper = [np.linspace(0, 1, m + 1) for m in (nb, nt)]
    if mode != "uniform":
        lower = 1 - (1 - lower) ** 2
        upper = upper**2
    study = dict(layers=(p, q, d["H"] * lower, d["H"] + d["h"] * upper))
    row, xyz, u = solve(k, n, order, study)
    row.update(route=route, level=level, mode=mode, nb=nb, nt=nt)
    row.update(sample(k, study, np.vstack((u, xyz.T))))
    print(route, level, mode, row["work"], flush=True)
    Path(f"{k}-{route}-{level}-{mode}-{order}.json").write_text(
        json.dumps(row, allow_nan=False)
    )


if __name__ == "__main__":
    for route in COUNTS:
        for level in range(2):
            for mode in ("uniform", "axial", "both"):
                for order in [8, 12] if level == 0 and mode == "both" else [8]:
                    run(sys.argv[1], route, level, mode, order)
