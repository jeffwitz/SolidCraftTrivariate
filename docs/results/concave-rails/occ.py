import sys

sys.path.insert(0, sys.prefix + "/lib")
import FreeCAD, Part

V = FreeCAD.Vector
for case in ("step", "pocket", "end"):
    if case in ("step", "end"):
        s = (
            Part.makeBox(11, 10, 5, V(5, 0, 0))
            .fuse(Part.makeBox(5, 10, 6, V(5, 0, 5)))
            .removeSplitter()
        )
        edges = [e for e in s.Edges if (e.CenterOfMass - V(10, 5, 5)).Length < 1e-8]
    else:
        s = Part.makeCylinder(15, 11).cut(Part.makeCylinder(10, 6, V(0, 0, 5)))
        edges = [
            e
            for e in s.Edges
            if isinstance(e.Curve, Part.Circle) and abs(e.BoundBox.ZMin - 5) < 1e-8
        ]
    assert len(edges) == 1
    for suffix, a in (("-sharp", s), ("", s.makeFillet(2, edges))):
        if case == "end":
            a = a.fuse(Part.makeBox(11, 4, 3, V(5, 10, 0))).removeSplitter()
        name = case + suffix
        a.exportStep(name + ".ref.step")
        b = Part.read(name + ".step")
        assert all(p.isValid() and len(p.Solids) == 1 for p in (a, b))
        d = a.cut(b).Volume, b.cut(a).Volume
        print(name, a.Volume, b.Volume, *d, flush=True)
        assert max(map(abs, d)) < 1e-7 and abs(a.Volume - b.Volume) < 1e-5

# Independent turned blank with a cylindrical bore and circular foot.
s = (
    Part.makeCylinder(16, 5)
    .fuse(Part.makeCylinder(10, 6, V(0, 0, 5)))
    .cut(Part.makeCylinder(5, 11))
    .removeSplitter()
)
edges = [
    e
    for e in s.Edges
    if isinstance(e.Curve, Part.Circle)
    and abs(e.Curve.Radius - 10) < 1e-8
    and abs(e.BoundBox.ZMin - 5) < 1e-8
]
assert len(edges) == 1
a = s.makeFillet(2, edges)
b = Part.read("boss.step")
assert all(p.isValid() and len(p.Solids) == 1 for p in (a, b))
d = a.cut(b).Volume, b.cut(a).Volume
print("boss", a.Volume, b.Volume, *d, flush=True)
assert max(map(abs, d)) < 1e-7 and abs(a.Volume - b.Volume) < 1e-5
