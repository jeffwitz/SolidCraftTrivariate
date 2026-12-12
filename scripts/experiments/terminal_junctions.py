"""Independent FreeCAD/OCCT probe for constant-size convex edge cuts (mm)."""

import FreeCAD as App
import Part
import math
import sys
from pathlib import Path

V = App.Vector


def unit(v):
    return v / v.Length


def tool(a, b, left, right, kind, size, extent):
    """Sweep the outside of the tangent profile beyond both ends of a rail."""
    axis = unit(b - a)

    def transverse(p):
        return unit(p - a - axis * (p - a).dot(axis))

    l, r = transverse(left), transverse(right)
    x = unit(l + r)
    cosine = l.dot(x)
    sine = x.cross(l).Length
    setback = size if kind == "chamfer" else size * cosine / sine
    origin = a - axis * extent
    p, q = origin + l * setback, origin + r * setback
    mid = origin + x * (size * (1 / sine - 1))
    edge = Part.makeLine(p, q) if kind == "chamfer" else Part.Arc(p, mid, q).toShape()
    # Inside a convex dihedral, points outside the two tangencies
    # already lie beyond the cut. Close the cutter outside the solid.
    back = Part.makePolygon([q, q - x * extent, p - x * extent, p])
    return Part.Face(Part.Wire([edge] + back.Edges)).extrude(
        axis * (3 * extent)
    ), setback


def pyramid(n, radius, height):
    tip = V(0, 0, height)
    base = [
        V(radius * math.cos(i * math.tau / n), radius * math.sin(i * math.tau / n), 0)
        for i in range(n)
    ]
    faces = [Part.Face(Part.makePolygon(base[::-1] + [base[-1]]))]
    for i, p in enumerate(base):
        faces.append(Part.Face(Part.makePolygon([base[i - 1], p, tip, base[i - 1]])))
    return Part.makeSolid(Part.makeShell(faces)), tip, base


def check(shape, tip, cuts, path, radii, top=None):
    assert shape.isValid() and shape.Volume > 0
    for k, cutter in enumerate(cuts):
        after = shape.cut(cutter)
        if (
            not after.isValid()
            or len(after.Solids) != 1
            or not 0 < after.Volume < shape.Volume
        ):
            raise ValueError((k, after.isValid(), len(after.Solids), after.Volume))
        shape = after
    shape.exportStep(str(path))
    reread = Part.read(str(path))
    assert reread.isValid() and len(reread.Solids) == 1
    gap = reread.distToShape(Part.Vertex(tip))[0]
    assert gap > 0 and math.isclose(reread.Volume, shape.Volume, rel_tol=1e-6)
    cylinders = [
        f.Surface.Radius for f in reread.Faces if isinstance(f.Surface, Part.Cylinder)
    ]
    assert len(cylinders) == len(radii), (path, cylinders, radii)
    assert all(
        math.isclose(a, b, rel_tol=1e-7)
        for a, b in zip(sorted(cylinders), sorted(radii))
    )
    if top is not None:
        assert math.isclose(max(v.Point.z for v in reread.Vertexes), top, rel_tol=1e-8)
    print(path.stem, "volume", reread.Volume, "tip clearance", gap, flush=True)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    shape, tip, base = pyramid(8, 10, 20)
    for count in (1, 2, len(base)):
        for mode in ("chamfer", "fillet", "mixed"):
            if count == 1 and mode == "mixed":
                continue
            cuts = []
            radii = []
            offsets = [0.0] * len(base)
            for i in range(count):
                kind = ("fillet" if i % 2 else "chamfer") if mode == "mixed" else mode
                size = (0.25 if i % 2 else 0.1) if mode == "mixed" else 0.25
                cutter, offsets[i] = tool(
                    tip, base[i], base[i - 1], base[(i + 1) % len(base)], kind, size, 50
                )
                cuts.append(cutter)
                if kind == "fillet":
                    radii.append(size)
            # Each triangular face has two parallel-to-edge contact lines.
            # At fraction f below the tip their widths sum to f times
            # the altitude from a base vertex to the opposite rail.
            fraction = max(
                (offsets[i - 1] + offsets[i])
                / (base[i - 1] - tip).cross(unit(base[i] - tip)).Length
                for i in range(len(base))
            )
            assert 0 < fraction < 1
            top = tip.z * (1 - fraction)
            clipped = shape.common(Part.makeBox(40, 40, top, V(-20, -20, 0)))
            check(clipped, tip, cuts, out / f"{mode}-{count}.step", radii, top)
    corner = V(0, 0, 0)
    axes = [V(10, 0, 0), V(0, 10, 0), V(0, 0, 10)]
    cuts = [
        tool(corner, a, axes[i - 1], axes[(i + 1) % 3], "fillet", radius, 30)[0]
        for i, (a, radius) in enumerate(zip(axes, (0.25, 0.125, 0.375)))
    ]
    for count in (2, 3):
        check(
            Part.makeBox(10, 10, 10),
            corner,
            cuts[:count],
            out / f"unequal-{count}.step",
            (0.25, 0.125, 0.375)[:count],
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
