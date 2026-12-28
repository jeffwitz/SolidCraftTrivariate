"""FreeCAD oracle for the corner cut on trihedral_stock.json."""

import sys
import FreeCAD, Part
from FreeCAD import Vector as P
import json
import pathlib

s = Part.read(sys.argv[1])
assert len(s.Solids) == 1 and s.isValid()
# Reference stock and four plane cuts in an independent B-rep kernel.
data = json.loads(pathlib.Path(__file__).with_name("trihedral_stock.json").read_text())
p = data["parents"][0]["controls"]


def point(h):
    return P(*(x / h[3] for x in h[:3]))


o = point(p[0])
d = [point(p[j]) - o for j in (4, 2, 1)]
v = [x * (r / x.Length) for x, r in zip(d, [3, 4, 5])]


def plane(*points):
    return Part.Face(Part.makePolygon([*points, points[0]]))


reference = Part.makeBox(38, 44, 26)
for i in range(3):
    wedge = plane(o, o + v[(i + 1) % 3], o + v[(i + 2) % 3]).extrude(d[i])
    reference = reference.cut(wedge)
a, b, c = [o + 2 * x for x in v]
tip = Part.makeSolid(
    Part.makeShell([plane(a, b, c), plane(o, b, a), plane(o, c, b), plane(o, a, c)])
)
if tip.Volume < 0:
    tip.reverse()
assert tip.isValid() and abs(tip.Volume - 80) < 1e-8
reference = reference.cut(tip)
assert reference.isValid() and len(reference.Solids) == 1
delta = [s.cut(reference).Volume, reference.cut(s).Volume]
print(
    "valid solids",
    len(s.Solids),
    "volumes",
    s.Volume,
    reference.Volume,
    "differences",
    delta,
)
assert abs(s.Volume - reference.Volume) < 1e-7 and max(map(abs, delta)) < 1e-7
