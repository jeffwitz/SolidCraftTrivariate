"""Check both STEP reimports and compare a planar limit with an OCCT fillet."""
import FreeCAD as App
import Part
import sys
import json
from pathlib import Path
from math import pi


def read(path):
    part = Part.read(path)
    print(path, "solids", len(part.Solids), "faces", len(part.Faces),
          "volume_mm3", part.Volume, "valid", part.isValid(), flush=True)
    assert len(part.Solids) == 1 and part.isValid()
    assert part.Solids[0].isClosed()
    return part.Solids[0]


def check_box(path, length=8, start=16):
    section = read(path)
    box = Part.makeBox(length, 30, 20, App.Vector(start, 0, 0))
    rail, = [e for e in box.Edges if e.CenterOfMass.y == e.CenterOfMass.z == 0]
    reference = box.makeFillet(2, [rail])
    assert reference.isValid()
    expected = length * (30 * 20 - (4 - pi))
    removed = reference.cut(section)
    extra = section.cut(reference)
    print("ideal_mm3", expected, "OCCT_mm3", reference.Volume,
          "missing_mm3", removed.Volume, "extra_mm3", extra.Volume, flush=True)
    assert removed.isValid() and extra.isValid()
    # Allow a 1 micron skin on the only approximated face.
    assert abs(section.Volume - expected) < length * pi * 1e-3
    assert abs(removed.Volume) + abs(extra.Volume) < length * pi * 1e-3


if __name__ == "__main__":
    if sys.argv[1] == "--stock":
        source = json.loads(Path(sys.argv[2]).read_text())
        source["parents"][0]["controls"] = [
            [40 * (i >> 2), 30 * ((i >> 1) & 1), 20 * (i & 1), 1] for i in range(8)
        ]
        Path(sys.argv[3]).write_text(json.dumps(source))
    else:
        read(sys.argv[2])
        check_box(sys.argv[1])
