"""Independent OCCT solid comparisons on both exchanged STEP files."""

import sys

sys.path.insert(0, sys.prefix + "/lib")
import FreeCAD  # noqa: F401
import Part
import sys
import json
from pathlib import Path

for k in sys.argv[1:]:
    a, b = Part.Shape(), Part.Shape()
    a.read(k + ".step")
    b.read(k + ".native.step")
    print(
        k, "shape", len(a.Solids), len(b.Solids), a.isValid(), b.isValid(), flush=True
    )
    assert a.isValid() and b.isValid() and len(a.Solids) == len(b.Solids) == 1
    a, b = a.Solids[0], b.Solids[0]
    out = dict(
        step=a.Volume,
        native_step=b.Volume,
        missing=abs(a.cut(b).Volume),
        extra=abs(b.cut(a).Volume),
        bbox=[
            list(s.BoundBox.Center)
            + [s.BoundBox.XLength, s.BoundBox.YLength, s.BoundBox.ZLength]
            for s in (a, b)
        ],
    )
    Path(k + ".material.json").write_text(json.dumps(out))
    print(k, out, flush=True)
