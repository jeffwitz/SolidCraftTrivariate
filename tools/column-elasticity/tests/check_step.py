"""Independent FreeCAD/OCCT verification for the installed review workflow."""

import sys

sys.path.insert(0, sys.prefix + "/lib")
import FreeCAD  # noqa: F401 - initialize the Part runtime
import Part
import math
import sys


def require(test):
    if not test:
        raise ValueError("host and native STEP comparison failed")


def bounds(s):
    b = s.optimalBoundingBox(False, False)
    return (b.XMin, b.XMax, b.YMin, b.YMax, b.ZMin, b.ZMax)


def compare(a, b):
    require(a.isValid() and len(a.Solids) == 1 and a.Volume > 0)
    require(b.isValid() and len(b.Solids) == 1 and b.Volume > 0)
    delta = abs(a.Volume - b.Volume)
    limit = max(abs(x - y) for x, y in zip(bounds(a), bounds(b)))
    diff = a.cut(b)
    require(diff.isValid())
    missing = abs(diff.Volume)
    surface = Part.makeCompound(b.Faces)
    samples = [v for v in a.Vertexes]
    samples.extend(
        Part.Vertex(e.valueAt((e.FirstParameter + e.LastParameter) / 2))
        for e in a.Edges
    )
    distances = [p.distToShape(surface)[0] for p in samples]
    require(all(math.isfinite(d) for d in distances))
    print(
        "volume",
        a.Volume,
        "delta",
        delta,
        "bounds",
        limit,
        "missing",
        missing,
        "samples",
        len(samples),
        "distance",
        max(distances),
    )
    require(delta < 1e-4 and missing < 1e-7 and limit < 1e-5 and max(distances) < 1e-5)


host, native = [Part.read(p) for p in sys.argv[1:]]
compare(host, native)
compare(native, host)
print("host comparison passed")
