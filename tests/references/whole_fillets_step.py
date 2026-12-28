"""Reconstruct the original stocks independently and check STEP solids."""
import FreeCAD as App
import Part
from itertools import product
import sys
from pathlib import Path
import json
from rounded_section import read, check_box


def stock(path):
    parent, = json.loads(Path(path).read_text())["parents"]
    n, m, l = parent["shape"]
    ds = parent["degrees"]
    assert [n, m, l] == [d+1 for d in ds]
    faces = []
    for axis, end in product(range(3), range(2)):
        a, b = (axis+1) % 3, (axis+2) % 3

        def point(i, j):
            idx = [0]*3
            idx[axis], idx[a], idx[b] = ds[axis]*end, i, j
            x, y, z, w = parent["controls"][(idx[0]*m+idx[1])*l+idx[2]]
            return App.Vector(x/w, y/w, z/w)

        surf = Part.BSplineSurface()
        poles = [[point(i, j) for j in range(ds[b]+1)] for i in range(ds[a]+1)]
        surf.buildFromPolesMultsKnots(poles, [ds[a]+1]*2, [ds[b]+1]*2, [0., 1.],
                                      [0., 1.], False, False, ds[a], ds[b])
        face = surf.toShape()
        if not end:
            face.reverse()
        faces.append(face)
    solid = Part.makeSolid(Part.makeShell(faces))
    assert solid.isValid() and solid.isClosed() and solid.Volume > 0
    return solid


def check(source, path):
    before, after = stock(source), read(path)
    outside = after.cut(before)
    removed = before.cut(after)
    assert outside.isValid() and removed.isValid() and len(removed.Solids) == 1
    print("original_mm3", before.Volume, "outside_mm3", outside.Volume,
          "cut_mm3", removed.Volume, flush=True)
    assert abs(outside.Volume) < 1e-6 and 0 < removed.Volume < before.Volume
    assert abs(after.Volume + removed.Volume - before.Volume) < 1e-3


if __name__ == "__main__":
    check_box(sys.argv[1], length=40, start=0)
    for i in range(2, len(sys.argv), 2):
        check(sys.argv[i], sys.argv[i+1])
