"""Wide native NURBS parents. Assemble a certified oriented tensor complex.

This path retains common primitive integer gauges even beyond machine words.
Only the planner knows the design keys. Join complete unswapped grids inside
one support group; never propagate cuts across parent boundaries.
"""

from itertools import product
import numpy as np
from src.exact.clamped import knots, knot, primitive, spans
from src.exact.box_bounds import same


def ends(f):
    return tuple(tuple(f[i, j]) for i, j in product((0, -1), repeat=2))


def join(grids, axis):
    def key(i, hi):
        group, ids, p = grids[i]
        return (
            group,
            ids.shape[:axis] + ids.shape[axis + 1 :],
            ends(p.take(-hi, axis=axis)),
        )

    starts = {key(i, 0): i for i in range(len(grids))}
    if len(starts) != len(grids):
        raise ValueError("nonunique span start")
    links = {i: starts[k] for i in range(len(grids)) if (k := key(i, 1)) in starts}
    tails = set(links.values())
    seen = set()
    for i, (group, _, _) in enumerate(grids):
        if i in tails:
            continue
        ids = []
        nets = []
        while True:
            if i in seen:
                raise ValueError("branched chain")
            seen.add(i)
            _, a, b = grids[i]
            if nets:
                if not np.array_equal(
                    nets[-1].take(-1, axis=axis), b.take(0, axis=axis)
                ):
                    raise ValueError("incompatible knots on joined face")
                b = b[(slice(None),) * axis + (slice(1, None),)]
            ids.append(a)
            nets.append(b)
            if i not in links:
                break
            i = links[i]
        yield group, np.concatenate(ids, axis), np.concatenate(nets, axis)
    if len(seen) != len(grids):
        raise ValueError("cyclic knots")


def orientation(a, b):
    for swap, x, y in product((False, True), repeat=3):
        p = b.swapaxes(0, 1) if swap else b
        p = p[:: -1 if x else 1, :: -1 if y else 1]
        if ends(p) == ends(a) and same(a, p):
            return dict(swap=swap, flip_first=x, flip_second=y)
    raise ValueError("incompatible oriented traces")


def region(pid, pos, ns, axis, hi):
    domain = [
        [knot(i, n), knot(i + 1, n)]
        for d, (i, n) in enumerate(zip(pos, ns))
        if d != axis
    ]
    return dict(parent=pid, axis=axis, upper=bool(hi), domain=domain)


def external(pos, ns, axis, hi):
    return pos[axis] == (ns[axis] - 1 if hi else 0)


def assemble(blocks, group, identity, source):
    """Input nets use unit gauge at the origin. Return temporary extraction order separately."""
    grids = []
    for i, c in enumerate(blocks):
        if c.net[0, 0, 0, 3] != 1:
            raise ValueError("expected unit corner gauge")
        deg = tuple(n - 1 for n in c.net.shape[:3])
        grids.append(((group(c), deg), np.array([[[i]]]), c.net))
    for a in (2, 1, 0):
        grids = list(join(grids, a))
    parents = []
    interfaces = []
    boundary = []
    open_faces = {}
    order = {}
    for (_, degrees), ids, net in grids:
        ns = ids.shape
        pid = identity(blocks[ids[0, 0, 0]])
        if pid in order:
            raise ValueError("duplicate logical parent")
        order[pid] = ids
        parents.append(
            dict(
                id=pid,
                degrees=list(degrees),
                shape=list(net.shape[:3]),
                knots=[knots(p, n) for p, n in zip(degrees, ns)],
                controls=primitive(net),
            )
        )
        for pos, i in np.ndenumerate(ids):
            c = blocks[i]
            for axis, hi in product(range(3), range(2)):
                if not external(pos, ns, axis, hi):
                    if (axis, hi) in c.boundary:
                        raise ValueError("buried external face")
                    continue
                r = region(pid, pos, ns, axis, hi)
                if (axis, hi) in c.boundary:
                    boundary.append(dict(region=r, **source(i, axis, hi)))
                    continue
                f = c.net.take(-hi, axis=axis)
                key = frozenset(ends(f))
                if key not in open_faces:
                    open_faces[key] = r, f
                    continue
                other, b = open_faces.pop(key)
                o = orientation(b, f)
                if (
                    other["upper"]
                    ^ (other["axis"] == 1)
                    ^ bool(hi)
                    ^ (axis == 1)
                    ^ o["swap"]
                    ^ o["flip_first"]
                    ^ o["flip_second"]
                ) is False:
                    raise ValueError("equal outward orientations")
                interfaces.append(dict(first=other, second=r, orientation=o))
    if open_faces:
        raise ValueError("open native sides")
    return dict(
        schema="native_nurbs_body_v1",
        parents=parents,
        interfaces=interfaces,
        boundary_regions=boundary,
        embedded_edges=[],
    ), order


def extract(body, order):
    """The witness is a permutation of addresses, never control points."""
    nets = [None] * sum(ids.size for ids in order.values())
    for parent in body["parents"]:
        ids = order[parent["id"]]
        for pos, p in spans(parent):
            i = ids[pos]
            if nets[i] is not None:
                raise ValueError("duplicate span")
            nets[i] = p
    if any(n is None for n in nets):
        raise ValueError("missing span")
    return nets


def boundary_faces(body):
    regions = {}
    for item in body["boundary_regions"]:
        r = item["region"]
        key = r["parent"], r["axis"], r["upper"], str(r["domain"])
        if key in regions:
            raise ValueError("duplicate region")
        regions[key] = item
    for p in body["parents"]:
        ns = [(v - 1) // d for v, d in zip(p["shape"], p["degrees"])]
        for pos, net in spans(p):
            for axis, hi in product(range(3), range(2)):
                if not external(pos, ns, axis, hi):
                    continue
                r = region(p["id"], pos, ns, axis, hi)
                item = regions.pop((p["id"], axis, bool(hi), str(r["domain"])), None)
                if item:
                    f = net.take(-hi, axis=axis)
                    yield item, f if bool(hi) ^ (axis == 1) else f[::-1]
    if regions:
        raise ValueError("invalid boundary region")
