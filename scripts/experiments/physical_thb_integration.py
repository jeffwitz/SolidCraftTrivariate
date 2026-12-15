"""Adaptive tensor panels and physical moments on THB leaves."""

from itertools import product
import os
import subprocess
import physical_prisms
from time import monotonic
import numpy as np
from physical_grid import GRID_MARGIN, tensor_factors, tensor_map, uniform_rules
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


def pilot_geometry(c, frame, face):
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
    # Keep the original position evaluation for ownership at dyadic knots.
    # Tensor contractions give derivatives without a samples x basis x 3 array.
    xyz = basis(c, grid(*lines), positions_only=True)
    _, tangent = tensor_map(c, deg, net, [(line, None) for line in lines])
    jac = np.stack([tangent(i) for i in range(3)], axis=2)
    return lines, xyz, frame["axes"].T @ jac / frame["h"][None, :, None]


def volume_pilots(cells, frame):
    """Reuse only unscaled geometry, private to this immutable solve."""
    remaining = 128 * 1024**2
    pilots = []
    for c in cells:
        if remaining >= 0:
            lines, x, speed = pilot_geometry(c, frame, None)
            remaining -= x.nbytes + speed.nbytes + sum(a.nbytes for a in lines)
        pilots.append((lines, x, speed) if remaining >= 0 else None)
    return pilots


def axes(c, frame, lay, face=None, pilot=None):
    """Re-locate and rescale every pilot against the current leaves."""
    lines, xyz, raw = pilot or pilot_geometry(c, frame, face)
    size = tuple(map(len, lines))
    lev = locate_leaf(frame, lay, xyz)[0]
    speed = raw.copy() if pilot is not None else raw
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
        dist = np.maximum(widths[1:], widths[:-1]) / (len(line) - 1)
        total = np.r_[0, np.cumsum(dist)]
        edges = np.interp(
            np.linspace(0, total[-1], 1 + max(1, int(np.ceil(total[-1] - 1e-8)))),
            total,
            line,
        )
        edges[0], edges[-1] = 0, 1
        out.append(edges)
    return out


def panel_rules(c, frame, lay, gauss_rule, face=None, pilot=None):
    u, w = gauss_rule

    def rule(edges):
        if len(edges) == 1:
            return edges, np.ones(1)
        d = np.diff(edges)
        x = (edges[:-1, None] + d[:, None] * u).ravel()
        wt = (d[:, None] * w).ravel()
        return x, wt

    return [rule(a) for a in axes(c, frame, lay, face, pilot)]


def panels(c, frame, lay, q, face=None):
    def chunks(x, wt):
        return [(x[i : i + 48], wt[i : i + 48]) for i in range(0, len(x), 48)]

    rules = panel_rules(c, frame, lay, gauss(1, q), face)
    for block in product(*(chunks(*r) for r in rules)):
        yield evaluate_rule(
            c, np.array(c["field_degrees"]), np.array(c["field_xyz"]), block, face
        )


def uniform_moments(frame, cells, q, kernel):
    n = frame["n"]
    count = int(np.prod(n))
    ids = np.arange(count)
    lay = dict(
        lookup=ids.reshape(n), levels=np.zeros_like(ids), scales=np.ones((1, 3), int)
    )
    return native_moments(cells, frame, lay, q, [0, count], kernel, uniform=True)


def native_moments(
    cells, frame, lay, q, start, kernel, pilots=None, *, uniform=False, subset=False
):
    """Pass the existing rule and grid as private in-memory arrays to Rust."""
    buf = bytearray()

    def indices(a):
        buf.extend(np.asarray(a, dtype="<u4").tobytes())

    def real(a):
        buf.extend(np.asarray(a, dtype="<f8").tobytes())

    real(frame["n"])
    real(frame["origin"])
    real(frame["h"])
    real(frame["axes"].T)
    real(GRID_MARGIN)
    lookup = lay["lookup"]
    level = lay["levels"]
    rows = np.arange(len(level))
    stride = np.zeros_like(rows)
    if lookup.ndim == 2:
        # The transverse layout stores one entry per column.
        lookup = lookup[None]
        scale = 2**level
        scales = np.column_stack((np.ones_like(rows), scale, scale))
        rows += (start[:-1] - lay["offsets"][:-1])[level]
        stride = np.diff(lay["offsets"])[level]
    else:
        scales = lay["scales"][level]
    indices([start[-1], *lookup.shape, len(level)])
    indices(np.column_stack((scales, rows, stride)))
    indices(lookup)
    samples = 0
    gauss_rule = gauss(1, q)
    for i, c in enumerate(cells):
        pilot = None if pilots is None else pilots[i]
        rules = (
            uniform_rules(c, frame, q)
            if uniform
            else panel_rules(c, frame, lay, gauss_rule, pilot=pilot)
        )
        deg, net = np.asarray(c["field_degrees"]), np.asarray(c["field_xyz"])
        factors, ctrl = tensor_factors(c, deg, net, rules)
        real(net[0])
        indices(deg + 1)
        real(ctrl)
        points = 1
        for (_, w), (v, d) in zip(rules, factors):
            block = np.column_stack((w, v, d))
            # Slice after evaluation, retaining the actual factors and weights.
            if subset:
                block = block[1::3]
            indices(len(block))
            real(block)
            points *= len(block)
        samples += points
    result = subprocess.run([kernel, "--thb-moments"], input=buf, capture_output=True)
    if result.returncode:
        raise ValueError(
            f"Native THB integration failed: {result.stderr.decode().strip()}"
        )
    mom = np.frombuffer(result.stdout, dtype="<f8").reshape(start[-1], 125)
    return mom, samples


def product_rule():
    rule = os.environ.get("SCT_THB_INTEGRATION", "gauss")
    if rule not in ("gauss", "product"):
        raise ValueError("SCT_THB_INTEGRATION must be gauss or product")
    return rule == "product"


def volume_rule(body, cells, frame, lay, q, start, kernel, pilots, *, subset=False):
    general = cells
    mom = None
    samples = 0
    if product_rule():
        if "scales" not in lay:
            raise ValueError("product integration requires a spatial THB layout")
        mom, samples, general, pilots = physical_prisms.partition(
            body, cells, frame, lay, q, start, pilots, panel_rules, subset
        )
    if general and kernel is None:
        if mom is None:
            mom = np.zeros((start[-1], 125))
        samples += add_moments(general, frame, lay, q, start, mom)
    elif general:
        part, count = native_moments(general, frame, lay, q, start, kernel, pilots, subset=subset)
        mom = part if mom is None else mom + part
        samples += count
    return mom, samples


def integrate(body, cells, frame, lay, job, q, *, kernel=None, pilots=None, loads=None):
    clock = monotonic()
    lengths = list(map(len, lay["rows"]))
    start = np.cumsum([0, *lengths])
    mom, samples = volume_rule(body, cells, frame, lay, q, start, kernel, pilots)
    volume = monotonic() - clock
    if loads is None:
        result = finish_integrals(body, cells, frame, lay, job, q, start, mom, samples)
    else:
        result = np.split(mom, start[1:-1]), loads, samples
    print(
        "THB quadrature",
        "rust" if kernel else "numpy",
        "order",
        q,
        "samples",
        samples,
        "volume_s",
        volume,
        "boundary_s",
        monotonic() - clock - volume,
        flush=True,
    )
    return result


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
