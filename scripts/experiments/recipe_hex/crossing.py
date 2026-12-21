"""C5: exact assembly of compatible swept tiles. Coordinates x,y,z in the sketch frame."""

from dataclasses import dataclass
import numpy as np
from src.exact.bernstein import Q, align, binet, tensor_degree
from src.exact.box_bounds import regularize
from layout import sections
from profiles import require
from rim import sweep_rim


@dataclass
class Block:
    key: tuple
    net: np.ndarray
    boundary: dict
    turn: bool = False


def block(key, net, tags):
    if net.shape[-1] == 3:
        h = np.full(net.shape[:-1] + (4,), Q(1), dtype=object)
        h[..., :3] = net
        net = h
    net, flip = regularize(net)
    return Block(
        key,
        net,
        {(axis, hi ^ int(flip and axis == 0)): v for (axis, hi), v in tags.items()},
    )


def crossed(turn, regular, axis, cache):
    # Exact graph composition F(u,v,w) = (X, Y, lo(X)+w*(hi(X)−lo(X)))
    # or x,z lifted along y. No inversion on a tangent rail.
    a = regular.p[0, 0, 0]
    b = regular.p[-1, 0, 0]
    x = (turn.p[..., 0] - a) / (b - a)
    require(x.min() >= 0 and x.max() <= 1, "turn support")
    lifts = []
    for i in range(2):
        line = regular.p[:, i, 1]
        key = (id(turn), tuple(line))
        if key not in cache:
            if all(v == line[0] for v in line):
                cache[key] = np.full(x.shape, line[0], dtype=object)
            else:
                cache[key] = binet(line, x)
        lifts.append(cache[key])
    shape = max((p.shape for p in lifts))
    p = tensor_degree(tensor_degree(turn.p, 0, shape[0] - 1), 1, shape[1] - 1)
    grid = np.empty((*shape, 2, 3), dtype=object)
    for i, w in enumerate(lifts):
        grid[..., i, 0] = p[..., 0]
        grid[..., i, axis] = p[..., 1]
        grid[..., i, 3 - axis] = w if w.shape == shape else w[0, 0]
    return grid


def tensor(a, b):
    p, q = align(a.p, b.p)
    grid = np.empty((len(p), 2, 2, 3), dtype=object)
    grid[..., 0] = p[:, :, 0, None]
    grid[..., 1] = p[:, :, 1, None]
    grid[..., 2] = q[:, None, :, 1]
    return grid


def bevel_face(base, deltas, yaxis):
    # One slab between the two design stations. Shift the front edge,
    # keep the second edge (wall contact) and exterior bands fixed.
    base, move = align(base, deltas)
    if yaxis == 1:
        base[:, 0, :, 0] += move[..., 0]
        base[:, 0, :, 2] += move[..., 1]
    else:
        base[:, :, 0, 0] += move[..., 0]
        base[:, :, 0, 2] += move[..., 1]
    return base


def pair_cell(y, z, front, motion, cache):
    require(not (y.cap and z.cap), "overlapping caps")
    if y.cap:
        net = crossed(y, z, 1, cache)
    elif z.cap:
        net = crossed(z, y, 2, cache)
    else:
        net = tensor(y, z)
    ky, kz = (2, 1) if z.cap else (1, 2)
    if front and z.moving is not None and motion:
        net = bevel_face(net, z.moving, ky)
    labels = {}
    if y.edge:
        labels[ky, y.edge[-1]] = ("through", *y.edge[:-1])
    if z.edge and y.zone not in ("rear", "rim1"):
        labels[kz, z.edge[-1]] = (
            "bevel" if front and motion else "lateral",
            *z.edge[:-1],
        )
    if front:
        labels[ky, 0] = "front"

    return net, labels, ky, kz


def travel(t, a, b, delta):
    # The upper contact line grows when the round shrinks. Keep the
    # fractional longitudinal stations on the whole line, not their XYZ.
    if t == a:
        return delta
    if t == b:
        return -delta
    if delta < 0 and a < t < b:
        return delta * ((b - t) - (t - a)) / (b - a)
    return Q(0)


def taper(t, a, b, delta=0):
    sign = -1 if t == a else 1 if t == b else 0
    return t + travel(t, a, b, delta), sign


def collar(net, stock, row, *, wall):
    """Transport regular tensor traces adjacent to the three moving sectors.

    At the moving centre, inward displacement = downward displacement.
    The core has two half-height lanes. Below them only the upper trace
    moves, also along the thin outer wall. At a miter both axes move.
    """
    guide = stock.layout_radius
    delta = stock.radius - guide
    if not delta or row > 3:
        return
    require(
        net.shape[1:] == (2, 2, 3)
        and np.array_equal(net[:, :, 0, :2], net[:, :, 1, :2]),
        "expected tensor collar",
    )
    x, X, y, Y, _ = stock.bounds
    limits = ((x + guide, X - guide), (y + guide, Y - guide))
    points = net[:, :, 0, :2]
    active = np.full(points.shape[:2], wall, dtype=bool)
    if not wall:
        for axis, (a, b) in enumerate(limits):
            for cut in (a, b):
                active |= (points[..., axis] == cut).all(axis=1 - axis, keepdims=True)
    offsets = np.zeros_like(points)
    for i, j in zip(*np.nonzero(active)):
        for axis, (a, b) in enumerate(limits):
            offsets[i, j, axis] = travel(points[i, j, axis], a, b, delta)
    for k in (0, 1):
        level = row - k
        if level <= 2:
            net[:, :, k, :2] += offsets
            net[:, :, k, 2] -= active * (level * delta / 2)


def side(stock, index, cut, ys, zs):
    # Close each short end. The contact stations and the miter use
    # the same longitudinal correspondence as the adjacent collar.
    _, _, yl, yh, h = stock.bounds
    r = stock.layout_radius
    radius = stock.radius
    d = stock.depth
    sign = -1 if not index else 1
    for j, y in enumerate(ys):
        if y.zone in ("rim0", "rim1"):
            continue
        require(not y.cap and y.edge is None, "near-end wall")
        lo, hi = [taper(t, yl + r, yh - r) for t in y.p[0, :, 1]]
        for k, z in enumerate(zs):
            if z.zone == "rim1":
                continue
            for layer, (low_coord, u) in enumerate([(Q(0), r - d), (r - d, r)]):
                net = np.array(
                    [
                        [
                            [[cut + sign * v, t + s * v, q] for q in z.p[0, :, 1]]
                            for t, s in (lo, hi)
                        ]
                        for v in (low_coord, u)
                    ]
                )
                collar(net, stock, len(zs) - k, wall=True)
                labels = {(0, 1): "end"} if layer else {}
                if not k:
                    labels[2, 0] = "base"
                yield block(("end", index, j, k, layer), net, labels)
        u, v = [taper(t, yl + r, yh - r, radius - r) for t in y.p[0, :, 1]]
        center = cut + sign * (r - radius)
        for k, net, lab in sweep_rim(radius, d, h - radius, center, sign, 0, u, v, r):
            yield block(("rim-x", index, j, k), net, lab)


def slab(stock, no, a, b, ys, zs, bevel):
    cache = {}
    x0, x1, y0, y1, h = stock.bounds
    r = stock.layout_radius
    radius = stock.radius
    for j, y in enumerate(ys):
        edge = y.zone in ("rim0", "rim1")
        for k, z in enumerate(zs):
            if z.zone == "plug" and y.zone not in ("rear", "rim1"):
                continue
            if edge and z.zone == "rim1":
                continue
            net, tags, ky, kz = pair_cell(y, z, j == 0, bevel, cache)
            if z.zone == "plug" and y.zone == "rear" and y.p[0, 0, 1] == stock.floor:
                tags[ky, 0] = "floor"
            if edge and (a == x0 + r or b == x1 - r):
                normal = y0 + r if y.zone == "rim0" else y1 - r
                idx = 0 if a == x0 + r else -1
                net[idx, :, :, 0] += (-1 if not idx else 1) * np.abs(
                    net[idx, :, :, 1] - normal
                )
            if not y.cap:
                collar(net, stock, len(zs) - k, wall=edge)
            if j == len(ys) - 1:
                tags[ky, 1] = "back"
            if not k:
                tags[kz, 0] = "base"
            if k == len(zs) - 1:
                tags[kz, 1] = "top"
            item = block(("grid", no, j, k), net, tags)
            item.turn = y.cap or z.cap
            yield item
    u, v = [taper(t, x0 + r, x1 - r, radius - r) for t in (a, b)]
    for normal, sign in [(y0 + radius, -1), (y1 - radius, 1)]:
        for k, net, tags in sweep_rim(
            radius, stock.depth, h - radius, normal, sign, 1, u, v, r
        ):
            yield block(("rim-y", no, sign, k), net, tags)


def emit(stock, bevel=True):
    for no, (a, b, ys, zs) in enumerate(sections(stock)):
        if no == 0:
            yield from side(stock, 0, a, ys, zs)
        yield from slab(stock, no, a, b, ys, zs, bevel)
    yield from side(stock, 1, b, ys, zs)
