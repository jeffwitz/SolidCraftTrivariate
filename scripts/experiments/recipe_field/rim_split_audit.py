"""One-sided trace checks for the four-prism control, including internal strips."""

from pathlib import Path
import sys
import json
from collections import defaultdict
from itertools import combinations
import numpy as np
from maps import Field, nodes
from rim_split import Split
from rim_jumps import physical, compare, stats
from rim_elements import geometry


def as_parent(sec, edge, points, t):
    p = sec.vertices[list(edge)]
    uv = p[0] + points[:, None] * (p[1] - p[0])
    return np.column_stack((uv, t))


def contact(out, sec, field, sol, q):
    points, w = nodes(q, 2)
    t = points[:, 1]
    for e, side, leg, p, axis in sec.panels:
        edge = (0, leg + 2) if not p.min() else (leg + 2, leg)
        (child,) = [c for c in sec.children if set(edge) <= set(c.tri)]
        x = as_parent(sec, edge, points[:, 0], t)
        a = np.stack([p, axis], axis=-1)
        d = np.stack([a[1, 0] - a[0, 0], a[0, 1] - a[0, 0]])
        y = (x[:, [leg - 1, 2]] - a[0, 0]) @ np.linalg.inv(d)
        hx = field.evaluate(e, np.insert(y, side[0], float(side[1]), axis=1))
        left = physical(child, child.local(x), None, sol)
        j = geometry(sec.xyz, x)[1]
        normal = np.cross(j[:, :, leg - 1], j[:, :, 2])
        compare(out, "R-H", left, hx, normal, w * (p.max() - p.min()))
    for left, right in combinations(sec.children, 2):
        edge = sorted(set(left.tri) & set(right.tri))
        if len(edge) != 2:
            continue
        x = as_parent(sec, edge, points[:, 0], t)
        a = physical(left, left.local(x), None, sol)
        b = physical(right, right.local(x), None, sol)
        j = geometry(sec.xyz, x)[1]
        tangent = sec.vertices[edge[1]] - sec.vertices[edge[0]]
        n = np.cross(j[:, :, :2] @ tangent, j[:, :, 2])
        compare(out, "R-internal", a, b, n, w)


def jumps(m, sol, q):
    field = Field(m.s, m.matrix @ sol)
    out = defaultdict(list)
    pending = {}
    p, w = nodes(q, 2)
    u, v = p[:, 0] * (1 - p[:, 1]), p[:, 1]
    for sec in m.parents:
        contact(out, sec, field, sol, q)
        for cell in sec.children:
            for k, row in enumerate(sec.ends):
                key = (tuple(row), cell.tri)
                x = np.column_stack([u, v, np.full_like(v, k)])
                data = physical(cell, x, None, sol)
                if key not in pending:
                    pending[key] = data
                else:
                    j = data[1]
                    compare(
                        out,
                        "R-end",
                        data,
                        pending.pop(key),
                        np.cross(j[:, :, 0], j[:, :, 1]),
                        w * (1 - v),
                    )
    if pending:
        raise ValueError("incomplete station")
    return stats(out)


def audit(root):
    m = Split()
    record = {}
    for tag in ("RP9", "RU9"):
        record[tag] = jumps(m, np.load(root / (tag + ".npz"))["u"], 7)
    test = jumps(m, np.random.default_rng(59123).standard_normal(m.affine.shape), 5)
    record["R-random-max-gap"] = max(r["max_gap_mm"] for r in test.values())
    (root / "split-jumps.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
