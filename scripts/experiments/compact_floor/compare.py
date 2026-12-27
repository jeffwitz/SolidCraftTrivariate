"""Independent OCCT solid and material audit against the SolidCraft STEP."""

import sys

sys.path.insert(0, sys.prefix + "/lib")
import FreeCAD  # noqa: F401  -- initialize the Part module
import Part

a, b = map(Part.read, sys.argv[1:3])
print(
    [(len(x.Solids), len(x.Faces), x.Volume, x.isValid()) for x in (a, b)], flush=True
)
d = [x.cut(y).Volume for x, y in [(a, b), (b, a)]]
print("directed material differences", d, flush=True)
assert all(x.isValid() and len(x.Solids) == 1 for x in (a, b))
assert max(map(abs, d)) < 1e-6 and abs(a.Volume - b.Volume) < 1e-4
