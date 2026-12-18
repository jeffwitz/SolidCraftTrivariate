"""Exact volume change of the isolated extruded notch only, not a bulk solver."""

from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys

from certify import incidence
from fan import audit


def area(curve):
    # Integral of y dx, using the product of a cubic and derivative quadratic.
    return sum(
        p[1]
        * (curve[j + 1][0] - curve[j][0])
        * F(comb(3, i) * comb(2, j), 2 * comb(5, i + j))
        for i, p in enumerate(curve)
        for j in range(3)
    )


def wall(nodes, e, side):
    row = [audit.pt(nodes[e][side + 16 * i][0])[:2] for i in range(4)]
    assert all(
        audit.pt(nodes[e][side + 16 * i + 4 * j][0])[:2] == p
        for i, p in enumerate(row)
        for j in range(4)
    )
    ends = []
    for k in (0, 12):
        z = {audit.pt(nodes[e][side + 16 * i + k][0])[2] for i in range(4)}
        assert len(z) == 1
        ends.append(z.pop())
    return (ends[1] - ends[0]) * area(row)


def change(source, out):
    _, old, flags, db, _ = audit.read(source)
    _, new, *_ = audit.read(out)
    fork, later, _ = incidence(source, out, db[1].keys())
    total = F(0)
    for i, n in fork.items():
        j = later[n]
        for side, index, sign in ((0, 4, 1), (3, 5, -1)):
            if flags[i][1][index] == "1" and flags[j][1][index] == "0":
                total += sign * (
                    wall(new, n, side) + wall(new, j, side) - wall(old, j, side)
                )
    print("dV mm^3", total, float(total))
    return total


if __name__ == "__main__":
    base, trial = map(Path, sys.argv[1:])
    assert change(base / "bridge.final.data", trial / "fan.data") == change(
        base / "bridgeplain.final.data", trial / "fanplain.data"
    )
