"""Optional STEP intake checks in a FreeCAD Python environment."""

from step_inventory import FreeCAD, Part, inventory, read_step
from math import isclose, pi
from pathlib import Path
from random import Random
import tempfile


FIXTURES = {
    "rectangle_internal_rectangle": (0, 1),
    "plate_blind_pocket": (0, 0),
    "fieldcraft_x64_y64": (2, 0),
    "l_bracket_polygon_holes_and_pocket": (1, 1),
    "c_section_two_holes": (2, 0),
}


def topology(record):
    shells = record["shells"]
    return next(s["genus"] for s in shells if s["outer"]), len(shells) - 1


def generated(path):
    rng = Random(0x5E71)
    axis = FreeCAD.Vector(1, 1, 1)
    for i in range(50):
        factor = rng.choice([0.5, 1, 2, 4])
        w, d, h = [rng.randint(10, 30) * factor for _ in range(3)]
        r = rng.randint(1, 3) * factor
        bore = Part.makeCylinder(r, h + 2, FreeCAD.Vector(w / 2, d / 2, -1))
        shape = Part.makeBox(w, d, h).cut(bore)
        shape.rotate(FreeCAD.Vector(), axis, 120 * (i % 3))
        shape.translate(FreeCAD.Vector(*[rng.randint(-30, 30) for _ in range(3)]))
        shape.exportStep(str(path))
        data = read_step(path)
        assert topology(data) == (1, 0)
        assert isclose(data["volume_mm3"], h * (w * d - pi * r * r), rel_tol=1e-8)
        faces = data["shells"][0]["faces"]
        assert sum(f["planar_candidate"] for f in faces) == 6
        assert len(faces) == 7


def main():
    for name, expected in FIXTURES.items():
        data = read_step(Path("docs/site/data") / name / (name + ".step"))
        assert topology(data) == expected
        shape = Part.read(
            str((Path("docs/site/data") / name / (name + ".step")).resolve())
        )
        shape.scale(2)
        shape.rotate(FreeCAD.Vector(), FreeCAD.Vector(1, 1, 1), 120)
        shape.translate(FreeCAD.Vector(-8, 5, 12))
        copy = inventory(shape)
        assert topology(copy) == expected
        assert isclose(copy["volume_mm3"], 8 * data["volume_mm3"], rel_tol=1e-8)
        print(name, expected, data["volume_mm3"])
    with tempfile.TemporaryDirectory() as d:
        generated(Path(d).resolve() / "roundtrip.step")
    box = Part.makeBox(1, 2, 3)
    for shape in [box.Faces[0], Part.makeCompound([box, box]), Part.makeSphere(1)]:
        try:
            inventory(shape)
        except ValueError:
            continue
        raise AssertionError("unexpected admission")
    print("STEP inventory passed: 5 repository files, 50 round trips, 3 refusals")


if __name__ == "__main__":
    main()
