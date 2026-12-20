"""Read the exact delivered C5 controls. No mesh generator or fit is called."""

from collections import Counter
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path

import numpy as np
from src.exact.bernstein import (
    Q,
    derivative,
    positive,
    align,
    value,
    interpolation,
    binet,
)
from src.exact.box_bounds import certify, same
from crossing import Block
from envelope import envelope, trace
from facecheck import Incidence, kind
from profiles import read
from rails import ROOT

FIXTURE = ROOT / "docs/results/opening-bevel-fit/inputs.zip"


def cells(path, expected=None):
    seen = set()
    hashes = sha256()
    with gzip.open(path, "rb") as data:
        for line in data:
            hashes.update(line)
            row = json.loads(line)
            shape = tuple(d + 1 for d in row["degree"])
            key = tuple(row["cell"])
            assert len(shape) == 3 and min(shape) >= 3 and key not in seen
            seen.add(key)
            p = np.array([[Q(s) for s in h] for h in row["controls"]]).reshape(
                *shape, 4
            )
            tags = {}
            for i, j, name, *source in row["boundary"]:
                assert (i, j) not in tags and i in range(3) and j in range(2)
                tags[i, j] = (
                    (name, source[1], Q(source[2]), Q(source[3]))
                    if len(source) == 4
                    else name
                )
            yield Block(key, p, tags), row
    if expected is not None:
        assert expected == hashes.hexdigest()


def graph_face(p, curve):
    # X of a turn patch is at most (3,1), possibly stored as (24,8) or
    # transposed. Recover it independently by interpolation and prove
    # the reduction by elevating back. The other coordinate MUST be H(X).
    (x, y) = curve.T
    if len(set(derivative(x))) != 1 or x[0] == x[-1]:
        return False
    u = (p[..., 0] - x[0]) / (x[-1] - x[0])
    for t in (u, u.T):
        if t.shape[0] < 4 or t.shape[1] < 2:
            continue
        ends = t[:, [0, -1]]
        r = interpolation(3) @ np.stack([value(ends, Q(i, 3)) for i in range(4)])
        if not same(r, t):
            continue
        assert min(r.flat) >= 0 and max(r.flat) <= 1
        image = binet(y, r)
        return same(p[..., 1], image if t is u else image.T)
    return False


def swept(f, curve):
    for p in (f, f.swapaxes(0, 1)):
        if np.all(p == p[:, :1]):
            if any(np.array_equal(*align(p[:, 0], h)) for h in (curve, curve[::-1])):
                return True
    return graph_face(f, curve)


def ruled(f, a, b, y0, d):
    # Front to contact: the beginning and end belong to separately
    # reconstructed loops. Verify even the interior controls.
    a, b = align(a, b)
    for edge in (a, a[::-1]):
        for back in (b, b[::-1]):
            net = np.stack([edge, back], axis=1)
            xyz = np.stack(
                [net[..., 0], np.tile([y0, y0 + d], (len(a), 1)), net[..., 1]], axis=-1
            )
            for p in (f, f.swapaxes(0, 1)):
                if same(p, xyz) or same(p[:, ::-1], xyz):
                    return True
    return False


def sources(inc, s, bevel):
    (_, _, y0, _, _) = s.bounds
    xy = trace(inc, "through", [0, 1], 2, Q(0))
    xz = trace(inc, "lateral", [0, 2], 1, s.floor)
    front = trace(inc, "bevel", [0, 2], 1, y0) if bevel else {}
    turns = []
    for rows in (xy, xz):
        spans = []
        for c in rows.values():
            v, w = derivative(c).T
            if max(v) != min(v):
                spans.append((min(c[:, 0]), max(c[:, 0])))
            else:
                assert positive(8 * abs(v[0]) - w, 6) and positive(8 * abs(v[0]) + w, 6)
        assert spans
        turns.append(spans)
    eps = min(Q(1, 5000), s.depth / 1024)
    gap = min(max(u - b, a - v) for a, b in turns[0] for u, v in turns[1])
    assert gap > 4 * eps
    count = Counter()
    for _, tag, f, _ in inc.external.values():
        t = kind(tag)
        if t not in ("through", "lateral", "bevel"):
            continue
        _, name, a, b = tag
        key = name, min(a, b), max(a, b)
        curve = (xy if t == "through" else xz)[key]
        assert (f[..., 3] == 1).all()
        if t == "bevel":
            assert ruled(f[..., :3], front[key], curve, y0, s.depth)
        else:
            assert swept(f[..., [0, 1 if t == "through" else 2]], curve), (tag, f.shape)
        count[t] += 1
    return dict(checked=count, turn_box_gap_mm=float(gap))


def verify(path, stock, bevel, expected):
    # For every face the four oriented corner identities are implicit in
    # this table of ordered corners by element. They determine *all* face
    # neighbours once Incidence has established a face-to-face complex.
    inc = Incidence()
    verts = {}
    topo = sha256()
    for c, r in cells(path, expected["sha256"]):
        proof = certify(c.net)
        assert proof == (Q(r["det_lower"]), Q(r["kappa_squared_upper"]), r["leaves"])
        inc.add(c)
        corners = []
        for ix in product([0, -1], repeat=3):
            p = c.net[ix]
            assert p[3] == 1
            corners.append(verts.setdefault(tuple(p[:3]), len(verts)))
        assert len(set(corners)) == 8
        fields = [c.key, r["degree"], r["boundary"], corners]
        topo.update(json.dumps(fields, separators=(",", ":")).encode() + b"\n")
    bound, rims = inc.close()
    assert bound == expected["boundary"] and inc.pairs == expected["paired_faces"]
    assert envelope(inc, stock, rims, bevel) == expected["seam_loops"]
    return dict(
        topology=topo.hexdigest(), vertices=len(verts), **sources(inc, stock, bevel)
    )


def review(root, label):
    from dataclasses import replace

    root = Path(root)
    report = json.loads((root / "report.json").read_text())
    stock = read(FIXTURE)
    if label == "motion":
        stock = stock.moved(Q(1, 2))
    elif label != "named":
        delta = {"depth": Q(1, 4), "shorter": Q(-1, 8), "longer": Q(3, 8)}[label]
        stock = replace(
            stock, floor=stock.floor + delta * (stock.bounds[3] - stock.floor)
        )
    return {
        stage: verify(
            root / f"{stage}.jsonl.gz", stock, stage == "after", report[stage]
        )
        for stage in ["before", "after"]
    }


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(review(*sys.argv[1:]), indent=2))
