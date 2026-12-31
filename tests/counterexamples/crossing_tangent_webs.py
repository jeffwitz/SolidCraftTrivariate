"""Independent exact check of one unrepresentable station.

These are two already adjusted supports, not an impossibility result for
all placements or for other boundary representations.
"""

from csv import DictReader
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path


def delta(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def norm(v):
    return sum(x**2 for x in v)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def check():
    model = json.loads(Path(__file__).with_suffix(".json").read_text(), parse_float=Q)
    steps = [x["params"]["feature"] for x in model["script"]["commands"]]
    with Path(__file__).with_suffix(".tsv").open() as f:
        rows = list(DictReader(f, delimiter="\t"))
    chords = []
    for i, j in enumerate((2, 5)):
        sketch = steps[j - 1]["sketch"]
        a, b = rows[2 * i : 2 * i + 2]
        assert a["next"] == b["previous"] == f"feature-{j+1}/sketch-{j}/l3"
        pts = []
        for record, index, guide in ((a, 3, 5), (b, 4, 4)):
            p = [Q(record[k]) for k in ("x", "y")]
            q = [Q(record[k]) for k in ("X", "Y")]
            assert sketch["points"][index]["pos"] == p
            circle = sketch["curves"][guide]
            o, r = sketch["points"][circle["c"]]["pos"], circle["r"]
            assert norm(delta(q, o)) == r**2
            assert norm(delta(q, p)) * 10**12 <= r**2
            pts.append(q)
        chords.append(pts)
    (a, b), (c, d) = chords
    u, v, w = delta(b, a), delta(d, c), delta(c, a)
    t = cross(w, v) / cross(u, v)
    s = cross(w, u) / cross(u, v)
    assert 0 < t < 1 and 0 < s < 1
    point = [a[i] + t * u[i] for i in range(2)]
    assert point == [c[i] + s * v[i] for i in range(2)]
    nm = [x * 10**6 for x in point]
    den = lcm(*(x.denominator for x in nm))
    bits = max(abs(int(x * den)).bit_length() for x in nm)
    print("Cartesian station in mm", *point)
    print("Primitive weight bits", den.bit_length(), "numerator bits", bits)
    assert den.bit_length() > 127


if __name__ == "__main__":
    check()
