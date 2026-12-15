"""Adaptive tensor panels and physical moments on THB leaves."""

from itertools import product
import numpy as np
from physical_grid import basis, grid, evaluate_rule, gauss, locate, boundary, shapes


def locate_leaf(frame, lay, x):
    ijk, t = locate(frame, x)
    v = ijk + t
    m = lay["lookup"]
    if m.ndim == 3:
        cell = np.minimum((v * lay["scales"][-1]).astype(int), np.array(m.shape) - 1)
        flat = m[tuple(cell.T)]
        lev = lay["levels"][flat]
        grid = v * lay["scales"][lev]
        indices = np.minimum(grid.astype(int), frame["n"] * lay["scales"][lev] - 1)
        return lev, flat - lay["offsets"][lev], grid - indices
    scale = m.shape[0] // frame["n"][1]
    sub = np.minimum((v[:, 1:] * scale).astype(int), np.array(m.shape) - 1)
    column = m[tuple(sub.T)]
    lev = lay["levels"][column]
    r = 2**lev
    yz = np.minimum(
        (v[:, 1:] * r[:, None]).astype(int), r[:, None] * frame["n"][1:] - 1
    )
    t[:, 1:] = v[:, 1:] * r[:, None] - yz
    row = column - lay["offsets"][lev] + ijk[:, 0] * np.diff(lay["offsets"])[lev]
    return lev, row, t


def axes(c, frame, lay, face=None):
    """Estimate mapped panel lengths on a pilot lattice in the background grid."""
    deg = np.array(c["field_degrees"])
    net = np.asarray(c["field_xyz"])
    pts = ((net - frame["origin"]) @ frame["axes"] / frame["h"]).reshape(*(deg + 1), 3)
    steps = []
    for i in range(3):
        length = np.linalg.norm(np.diff(pts, axis=i), axis=-1).sum(axis=i).max()
        steps.append(min(48, max(4, int(np.ceil(5 * length)))))
    lines = [np.linspace(0, 1, k + 1) for k in steps]
    if face is not None:
        lines[face[0]] = np.array([face[1]], float)
    size = tuple(map(len, lines))
    v, _, jac = basis(c, grid(*lines))
    lev = locate_leaf(frame, lay, v @ net)[0]
    speed = frame["axes"].T @ jac / frame["h"][None, :, None]
    if "scales" in lay:
        speed *= lay["scales"][lev, :, None]
    else:
        speed[:, 1:, :] *= (2.0**lev)[:, None, None]
    metric = np.linalg.norm(speed, axis=1).reshape(*size, 3)
    out = []
    for i, line in enumerate(lines):
        if len(line) == 1:
            out.append(line)
            continue
        widths = np.moveaxis(metric[..., i], i, 0).reshape(len(line), -1).max(1)
        dist = np.maximum(widths[1:], widths[:-1]) / steps[i]
        total = np.r_[0, np.cumsum(dist)]
        edges = np.interp(
            np.linspace(0, total[-1], 1 + max(1, int(np.ceil(total[-1] - 1e-8)))),
            total,
            line,
        )
        edges[0], edges[-1] = 0, 1
        out.append(edges)
    return out


def panels(c, frame, lay, q, face=None):
    u, w = gauss(1, q)

    def rule(edges):
        if len(edges) == 1:
            return [(edges, np.ones(1))]
        d = np.diff(edges)
        x = (edges[:-1, None] + d[:, None] * u).ravel()
        wt = (d[:, None] * w).ravel()
        return [(x[i : i + 48], wt[i : i + 48]) for i in range(0, len(x), 48)]

    for block in product(*map(rule, axes(c, frame, lay, face))):
        yield evaluate_rule(
            c, np.array(c["field_degrees"]), np.array(c["field_xyz"]), block, face
        )


def integrate(body, cells, frame, lay, job, q):
    lengths = list(map(len, lay["rows"]))
    start = np.cumsum([0, *lengths])
    mom = np.zeros((start[-1], 125))
    samples = add_moments(cells, frame, lay, q, start, mom)
    return finish_integrals(body, cells, frame, lay, job, q, start, mom, samples)


def add_moments(cells, frame, lay, q, start, mom):
    samples = 0
    for c in cells:
        for x, w in panels(c, frame, lay, q):
            lev, row, t = locate_leaf(frame, lay, x)
            samples += len(t)
            ids = start[lev] + row
            order = np.argsort(ids)
            s = np.r_[0, np.flatnonzero(np.diff(ids[order])) + 1]
            t = t[order]
            a, b, d = np.stack([np.ones_like(t), t, t * t, t**3, t**4], 2).transpose(
                1, 0, 2
            )
            yz = np.einsum("ij,ik->ijk", b, d).reshape(len(t), 25)
            a *= w[order, None]
            for i, j in zip(s, np.r_[s[1:], len(t)]):
                mom[ids[order[i]]] += (a[i:j].T @ yz[i:j]).ravel()
    return samples


def finish_integrals(body, cells, frame, lay, job, q, start, mom, samples):
    f = np.zeros((start[-1], 27))
    (load,) = job["loads"]
    for c, k, z in boundary(body, cells, load["select"]["feature"]):
        for x, w in panels(c, frame, lay, max(q, job["order"]), (k, z)):
            lev, row, t = locate_leaf(frame, lay, x)
            v, _ = shapes(t, frame["h"])
            np.add.at(f, start[lev] + row, w[:, None] * v)
    return np.split(mom, start[1:-1]), np.split(f, start[1:-1]), samples
