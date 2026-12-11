"""Verify matching occupied material using FreeCAD's independent OCCT Boolean."""
import json
import sys

import FreeCAD
import Part

source, result = [Part.read(path) for path in sys.argv[1:]]
assert source.isValid() and source.isClosed() and len(source.Solids) == 1
assert result.isValid() and result.isClosed() and len(result.Solids) == 1
tool = Part.makeBox(1.2, 2.5, 1, FreeCAD.Vector(4.4, 7.5, 7.5))
oracle = source.cut(tool)
assert oracle.isValid() and len(oracle.Solids) == 1
upper = Part.makeBox(15, 10, 1.25, FreeCAD.Vector(0, 0, 8.75))
a, b = source.common(upper), result.common(upper)
assert a.Solids and b.Solids
comparisons = {
    "excess": result.cut(oracle),
    "missing": oracle.cut(result),
    "upper_excess": b.cut(a),
    "upper_missing": a.cut(b),
}
print(json.dumps({key: len(shape.Solids) for key, shape in comparisons.items()}))
assert all(not shape.Solids for shape in comparisons.values())
