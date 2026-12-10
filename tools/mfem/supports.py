"""Exact rigid-mode constraint check for each connected rational Q2 component."""

from collections import defaultdict
from fractions import Fraction


def verify_supports(manifest, resolved):
    cells = manifest["cells"]
    names = {c["id"]: i for i, c in enumerate(cells)}
    graph = defaultdict(set)
    for f in manifest["c0_faces"]:
        a, b = [names[f[k]["patch"]] for k in ("first", "second")]
        graph[a].add(b)
        graph[b].add(a)
    rows = defaultdict(list)
    for f in resolved["supports"]:
        p = f["patch"]
        side = f["side"]
        axis = "uvw".index(side[0])
        if not (type(p) is int and 0 <= p < len(cells) and side[1:] in ("0", "1")):
            raise ValueError("invalid support side")
        groups = tuple(f["components"])
        if not groups or any(type(i) is not int or i not in (0, 1, 2) for i in groups):
            raise ValueError("invalid support components")
        for i, h in enumerate(cells[p]["controls_homogeneous"]):
            if (i // (9, 3, 1)[axis]) % 3 != 2 * int(side[1]):
                continue
            x, y, z = (Fraction(t, h[3]) for t in h[:3])
            rigid = ((1, 0, 0, 0, z, -y), (0, 1, 0, -z, 0, x), (0, 0, 1, y, -x, 0))
            rows[p].extend(rigid[d] for d in groups)
    seen = set()
    for seed in range(len(cells)):
        if seed in seen:
            continue
        queue = [seed]
        seen.add(seed)
        for i in queue:
            for j in graph[i] - seen:
                seen.add(j)
                queue.append(j)
        pivots = {}
        for row in (r for p in queue for r in rows[p]):
            row = list(map(Fraction, row))
            for j in range(6):
                a = row[j]
                if not a:
                    continue
                if j not in pivots:
                    pivots[j] = [x / a for x in row]
                    break
                row = [v - a * t for v, t in zip(row, pivots[j])]
            if len(pivots) == 6:
                break
        if len(pivots) != 6:
            raise ValueError(
                f"unconstrained rigid motions on component containing patch {seed}"
            )
