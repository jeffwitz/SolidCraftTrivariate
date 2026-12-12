"""Reopen native exports in FreeCAD and compare with separate OCCT cuts."""
import FreeCAD  # initialize the runtime before loading Part
import Part
from pathlib import Path
import sys

native, reference = map(Path, sys.argv[1:])
files = sorted(native.glob("*.json.step"))
assert len(files) == 58
for path in files:
    shape = Part.read(str(path))
    assert shape.isValid() and len(shape.Solids) == 1 and shape.Volume > 0, path
    if not path.name.startswith("generated-"):
        other = Part.read(str(reference / path.name.replace(".json", "")))
        assert abs(shape.Volume - other.Volume) < 1e-6, path
        print(path.name, shape.Volume, other.Volume, shape.Volume - other.Volume)
print(len(files), "valid")
