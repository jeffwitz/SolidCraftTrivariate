"""Read the oriented discrete complex of a certified crossing. No cross-model XYZ."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import product
import json

import numpy as np

from src.exact.box_bounds import same
from src.exact.clamped import spans
from src.nurbs_body.compiled import external, region
from cross_native import compile_native, definition, encode
from facecheck import canonical, faces
from layout import sections
from profiles import require

IDENTITY = (0, 1, 2, 3)
BITS = tuple(product(range(2), repeat=2))


@dataclass(frozen=True)
class Cell:
    # Local side 2*a+h. Interior entries: other cell, its side, local corner
    # permutation to that side. The integers identifying cells are opaque.
    links: tuple
    skin: tuple
    parent: int
    degree: tuple
    weights: str
    constructor: tuple
    sheet: int | None
    sweep: int | None
    kind: str = "hex"


def inverse(p):
    return tuple(p.index(j) for j in IDENTITY)


def permutation(swap, flip_first, flip_second):
    # Reader convention: transpose the second face first, then reverse rows/cols.
    def index(i, j):
        u, v = i ^ flip_first, j ^ flip_second
        return 2 * v + u if swap else 2 * u + v

    return tuple(index(i, j) for i, j in BITS)


def owner(item):
    meta = item["metadata"]
    return (
        meta.get("support"),
        item["feature"],
        tuple(sorted(item["lineage"].items())),
    )


def cube(p):
    return tuple(tuple(p[-i, -j, -k]) for i, j, k in product(range(2), repeat=3))


def addresses(body, blocks):
    """Only WITHIN a single replay, attach the constructor to each span."""
    indices = {cube(c.net): i for i, c in enumerate(blocks)}
    require(len(indices) == len(blocks), "duplicate replayed cell")
    for number, parent in enumerate(body["parents"]):
        ns = tuple(
            (n - 1) // p
            for n, p in zip(parent["shape"], parent["degrees"], strict=True)
        )
        ids = np.empty(ns, dtype=int)
        for pos, net in spans(parent):
            i = indices.pop(cube(net), None)
            require(
                i is not None and np.array_equal(blocks[i].net, net),
                "unmatched address",
            )
            ids[pos] = i
        yield number, parent["id"], ids
    require(not indices, "missing span")


def check_faces(cells, blocks):
    """Independent exact trace pairing, not the native adjacency table."""
    pending, closed = {}, set()
    for i, c in enumerate(blocks):
        for (a, h), f in faces(c):
            side = 2 * a + h
            key, net, sign = canonical(f)
            sign *= (-1) ** a * (2 * h - 1)
            require(key not in closed, "multiple face")
            corners = tuple(tuple(f[-u, -v]) for u, v in BITS)
            if (a, h) in c.boundary:
                require(
                    key not in pending and cells[i].skin[side] is not None, "wrong skin"
                )
            elif key in pending:
                j, other, opposite, g, row = pending.pop(key)
                p = tuple(row.index(t) for t in corners)
                require(i != j and opposite == -sign and same(g, net), "trace mismatch")
                require(
                    cells[i].links[side] == (j, other, p)
                    and cells[j].links[other] == (i, side, inverse(p)),
                    "wrong gluing",
                )
            else:
                pending[key] = (i, side, sign, net, corners)
                continue
            closed.add(key)
    require(not pending, "unpaired replay face")


def incidence(body, blocks, classify):
    """Tensor succession inside a parent; explicit rectangles between parents."""
    require(len(blocks) > 0, "empty complex")
    links = [[None] * 6 for _ in blocks]
    skin = [[None] * 6 for _ in blocks]
    parents = [None] * len(blocks)
    free = {}
    for number, pid, ids in addresses(body, blocks):
        for pos in np.ndindex(ids.shape):
            i = int(ids[pos])
            parents[i] = number
            for side in range(6):
                a, h = divmod(side, 2)
                if external(pos, ids.shape, a, h):
                    r = encode(region(pid, pos, ids.shape, a, h))
                    require(r not in free, "duplicate parent region")
                    free[r] = i, side
                else:
                    other = list(pos)
                    other[a] += 2 * h - 1
                    links[i][side] = (int(ids[tuple(other)]), side ^ 1, IDENTITY)

    def take(r):
        k = encode(r)
        require(k in free, "duplicate or unknown region")
        return free.pop(k)

    for seam in body["interfaces"]:
        i, a = take(seam["first"])
        j, b = take(seam["second"])
        p = permutation(**seam["orientation"])
        links[i][a] = j, b, p
        links[j][b] = i, a, inverse(p)
    for item in body["boundary_regions"]:
        i, a = take(item["region"])
        skin[i][a] = owner(item)
    require(not free, "missing native incidence")
    cells = {}
    for i, c in enumerate(blocks):
        deg = tuple(d - 1 for d in c.net.shape[:3])
        weights = (
            "constant" if np.all(c.net[..., 3] == c.net[0, 0, 0, 3]) else "varying"
        )
        cells[i] = Cell(
            tuple(links[i]), tuple(skin[i]), parents[i], deg, weights, *classify(c.key)
        )
    check_faces(cells, blocks)
    return cells


def generators(stock):
    """Use actual planner branches; ordinal addresses do not enter role labels."""
    slabs = [(ys, zs) for _, _, ys, zs in sections(stock)]
    last = len(slabs) - 1

    def classify(key):
        kind, n, j, k, *rest = key
        if kind in ("end", "rim-x"):
            ys, zs = slabs[last if n else 0]
            return (kind, n, ys[j].zone, zs[k].zone if rest else k, *rest), None, None
        miter = -1 if n == 0 else 1 if n == last else 0
        if kind == "rim-y":
            return (kind, j, k, miter), n, 2
        require(kind == "grid", "unknown grid constructor")
        ys, zs = slabs[n]
        y, z = ys[j], zs[k]
        code = (
            kind,
            y.zone,
            z.zone,
            y.cap,
            z.cap,
            j == 0 and z.moving is not None,
            miter if y.zone in ("rim0", "rim1") else 0,
        )
        return code, n, None if y.cap or z.cap else 0

    return classify


def read(path):
    data = path.read_bytes()
    sha = sha256(data).hexdigest()
    m = json.loads(data)
    require(
        path.name == f"native-{m['uuid']}-{sha}.json" and encode(m) == data,
        "noncanonical or stale native file",
    )
    del data
    _, blocks, audit = compile_native(m, replay=True)
    cells = incidence(m["body"], blocks, generators(definition(m)[1]))
    require(
        len(cells) == audit["hexes"]
        and sum(sum(v is not None for v in c.links) for c in cells.values())
        == 2 * audit["paired_faces"],
        "replay face count",
    )
    return sha, cells
