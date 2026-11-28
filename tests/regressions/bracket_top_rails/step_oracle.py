"""Check the material removed from both exterior top rails and their miter."""

import json
import math
import os
from pathlib import Path

import FreeCAD as App
import Part


def read_solid(path):
    shape = Part.read(str(path))
    assert len(shape.Solids) == len(shape.Shells) == 1, path
    solid = shape.Solids[0]
    assert solid.isValid() and solid.isClosed(), path
    return solid


def bounds(solid):
    box = solid.BoundBox
    return [box.XMin, box.YMin, box.ZMin, box.XMax, box.YMax, box.ZMax]


def verify(directory, radius, rail):
    source = read_solid(directory / "sharp.step")
    report = {}
    for operation in ("chamfer", "fillet"):
        solid = read_solid(directory / (operation + ".step"))
        if operation == "chamfer":
            i1 = radius**2 / 2
            i2 = radius**3 / 3
        else:
            i1 = radius**2 * (1 - math.pi / 4)
            i2 = radius**3 * (5 / 3 - math.pi / 2)
        if rail == "outer":
            expected_loss = 110 * i1 - i2
        else:
            # Straight runs join a 90-degree concave return of radius 6 mm.
            expected_loss = (82 + 3 * math.pi) * i1 + math.pi * i2 / 4
        loss = source.Volume - solid.Volume
        assert abs(expected_loss - loss) < 2e-5, (operation, expected_loss, loss)
        assert max(abs(a-b) for a, b in zip(bounds(source), bounds(solid))) < 1e-5
        probes = [((40, 4, 20), False), ((4, 32, 20), False),
                  ((40, 4, 25), True), ((4, 32, 25), True)]
        for fraction in (0.15, 0.5, 0.85):
            depth = radius * fraction
            z = depth if rail == "inner-bottom" else 40 - depth
            width = (radius - depth if operation == "chamfer" else
                     radius - math.sqrt(2 * radius * depth - depth**2))
            offset = min(radius / 100, width / 3)
            for sign in (-1, 1):
                distance = width + sign * offset
                if rail != "outer":
                    probes.extend([((45, 8 - distance, z), sign > 0),
                                   ((8 - distance, 35, z), sign > 0)])
                    for angle in (0.1, 0.4, 0.8, 1.1, 1.4):
                        local_radius = 6 + distance
                        probes.append(((14 - local_radius * math.cos(angle),
                                        14 - local_radius * math.sin(angle), z), sign > 0))
                    continue
                probes.extend([((45, distance, z), sign > 0),
                               ((distance, 35, z), sign > 0)])
                for other in (-1, 1):
                    probes.append(((distance, width + other * offset, z),
                                   sign > 0 and other > 0))
        for xyz, expected in probes:
            observed = solid.isInside(App.Vector(*xyz), 1e-7, False)
            assert observed == expected, (operation, xyz, observed, expected)
        report[operation] = dict(removed_mm3=loss, expected_mm3=expected_loss,
                                 probes=len(probes))
    return report


directory = Path(os.environ["SCT_STEP_DIR"])
rail = os.environ.get("SCT_RAIL", "outer")
assert rail in ("outer", "inner-top", "inner-bottom")
results = verify(directory, float(os.environ.get("SCT_RADIUS_MM", "0.25")), rail)
(directory / "top-rail-oracle.json").write_text(json.dumps(results, indent=2) + "\n")
