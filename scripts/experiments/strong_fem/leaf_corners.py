"""Adversarial crossed traces around a common corner, with exact checks."""

import csv
from fractions import Fraction as F
from itertools import product
import random

from leaf_closure import close, select
from leaf_geometry import UNIT, check_cover, check_final, nets, edge_list, intervals
from trace import Plane, pairs


def layout(rng, example=False):
    tiles = []
    marked = []
    s = rng.randint(1, 11)
    tx, ty = rng.randint(-200, 200), rng.randint(-200, 200)
    for i, (x, y) in enumerate(product(range(2), repeat=2)):
        # Rotate local axes without changing the positive orientation.
        turn = 0 if example else rng.randrange(4)
        control = []
        for u, v in product((0, 1), repeat=2):
            for _ in range(turn):
                u, v = 1 - v, u
            control.append([tx + s * (x + u), ty + s * (y + v), 1])
        tiles.append(dict(id=str(i), d=[1, 1, 1], net=control))

        def split(j):
            cut = F(1 + i, 5) if example else F(rng.randint(1, 14) * 8 + i + 1, 127)
            return intervals([*UNIT, cut])

        marked.extend((i, u, v) for u, v in product(split(0), split(1)))
    return tiles, marked


def verify(tiles, marked, base, method):
    final, passes = close(tiles, marked, method)
    check_cover(final, len(tiles))
    p = Plane(nets(tiles, final), 1)
    check_final(p, base)
    return dict(passes=passes, added=len(final) - len(marked), width=p.stats["width"])


def check_one(trial, rng):
    tiles, marked = layout(rng, trial == 0)
    base = Plane(tiles, 1)
    contacts = list(pairs(edge_list(nets(tiles, marked))))
    selected = select(contacts)
    assert selected
    sides = {}
    for e, f, u, v in contacts:
        if abs(u[1] - u[0]) < 1 and abs(v[1] - v[0]) < 1:
            for a in (e, f):
                sides.setdefault(a.index // 4, set()).add(a.index % 4 // 2)
    corners = sum(len(v) == 2 for v in sides.values())
    row = dict(trial=trial, corners=corners, selected=len(selected))
    for mode in ("strip", "bounded", "hybrid"):
        try:
            stats = verify(tiles, marked, base, mode)
        except (ValueError, AssertionError) as err:
            if mode != "strip":
                raise
            stats = dict(passes=-1, added=-1, width=-1)
            print(trial, repr(err), flush=True)
        row.update({mode + "_" + k: v for k, v in stats.items()})
    return row


if __name__ == "__main__":
    rng = random.Random(20261224)
    with open("corners.csv", "w") as out:
        for i in range(101):
            row = check_one(i, rng)
            if not i:
                writer = csv.DictWriter(out, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
