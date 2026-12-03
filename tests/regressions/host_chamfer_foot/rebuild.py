"""Reconstruct the localized cutter for the December 3 desktop regression."""

import FreeCAD as App
App.newDocument()

import argparse
import math
import Part
from FreeCAD import Vector


def single_solid(shape):
    if len(shape.Solids) != 1 or not shape.isValid():
        raise ValueError("Expected one valid solid")
    return shape.Solids[0]


def taper(along_x):
    radius = 0.125
    setback = math.sqrt(2) - 1
    arc = [(0, -setback), (0, 0), (setback / math.sqrt(2), setback / math.sqrt(2))]

    def surface(section, weights):
        poles = []
        # The cubic radius has zero derivative at both ends.
        for i, scale in enumerate((radius, radius, 0, 0)):
            t = i / 3
            row = []
            for inward, height in section:
                a, z = inward * scale, 18 + height * scale
                row.append(Vector(39 - t, a, z) if along_x else Vector(40 - a, 1 + t, z))
            poles.append(row)
        n = len(section)
        spline = Part.BSplineSurface()
        spline.buildFromPolesMultsKnots(
            poles, [4, 4], [n, n], [0, 1], [0, 1], False, False, 3, n - 1, [weights] * 4
        )
        return spline.toShape()

    sides = [surface(arc, [1, math.cos(math.pi / 8), 1]),
             surface(arc[:2], [1, 1]), surface(arc[1:], [1, 1])]
    end = []
    for side in sides:
        candidates = [e for e in side.Edges if e.Length > 0 and all(
            abs(v.Point.x - 39 if along_x else v.Point.y - 1) < 1e-8 for v in e.Vertexes)]
        if len(candidates) != 1:
            raise ValueError("Missing or ambiguous end edge")
        end.extend(candidates)
    cap = Part.Face(Part.Wire(Part.__sortEdges__(end)))
    solid = Part.makeSolid(Part.makeShell([*sides, cap]))
    if solid.Volume < 0:
        solid.reverse()
    return single_solid(solid)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", help="STEP after the 0.25 mm Fillet3")
    parser.add_argument("propagated", help="Same body after the tangent-chain 0.125 mm host fillet")
    parser.add_argument("output", help="Destination STEP for the local cutter")
    args = parser.parse_args()
    before = single_solid(Part.read(args.before))
    propagated = single_solid(Part.read(args.propagated))
    window = Part.makeBox(1.5, 1.5, 1.2, Vector(39, -0.5, 17.4))
    core = single_solid(before.common(window).cut(propagated.common(window)))
    tool = single_solid(core.fuse([taper(True), taper(False)]).removeSplitter())
    single_solid(before.cut(tool).removeSplitter())
    tool.exportStep(args.output)


if __name__ == "__main__":
    main()
