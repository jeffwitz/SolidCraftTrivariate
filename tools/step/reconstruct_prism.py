"""Reconstruct an analytical STEP extrusion in its own local frame."""

from step_inventory import FreeCAD, Part, inventory
from step_supports import plane, line, circle, cylinder
import argparse
import hashlib
from math import pi, fsum
import json
from pathlib import Path
import subprocess
import tempfile


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def ends(edge):
    return [v.Point for v in edge.Vertexes]


def frame(face, tol):
    lines = [e for e in face.OuterWire.Edges if line(e, tol)]
    require(lines, "need a polygonal outer loop")
    a, b = ends(max(lines, key=lambda e: e.Length))
    z = -face.normalAt(0, 0)
    x = (b - a).normalize()
    rot = FreeCAD.Rotation(x, z.cross(x), z, "ZXY")
    inv = rot.inverted()
    corners = [inv.multVec(v.Point - a) for v in face.Vertexes]
    offset = FreeCAD.Vector(min(v.x for v in corners), min(v.y for v in corners), 0)
    return FreeCAD.Placement(a + rot.multVec(offset), rot)


def wall_section(wall, start, end, frame_inv, h, tol, z0=0):
    lower = [e for e in start.Edges if any(e.isSame(w) for w in wall.Edges)]
    upper = [e for e in end.Edges if any(e.isSame(w) for w in wall.Edges)]
    require(len(lower) == len(upper) == 1, "wall must reach both caps once")
    a, b = lower[0], upper[0]
    kind = line(a, tol)
    require(kind == line(b, tol) and len(wall.Wires) == 1, "unmatched wall profiles")
    lo, hi = [[frame_inv.multVec(v) for v in ends(e)] for e in (a, b)]
    dz = FreeCAD.Vector(0, 0, h)
    if kind:
        require(plane(wall, tol) and len(lo) == len(hi) == 2, "nonplanar wall")
        require(
            all(min((p + dz - q).Length for q in hi) <= tol for p in lo),
            "tapered profile",
        )
        result = ["line", lo[0].x, lo[0].y, lo[1].x, lo[1].y]
        count = 2
    else:
        axis = -start.normalAt(0, 0)
        c, r = circle(a, axis, tol)
        d, s = circle(b, axis, tol)
        require(cylinder(wall, c, r, axis, tol), "noncylindrical bore")
        ca, cb = map(frame_inv.multVec, (c, d))
        require((ca + dz - cb).Length <= tol and abs(r - s) <= tol, "unequal bore")
        result = ["circle", ca.x, ca.y, r]
        count = 1
    sides = [e for e in wall.Edges if not (a.isSame(e) or b.isSame(e))]
    require(len(sides) == count, "split or missing axial wall edges")
    for e in sides:
        require(line(e, tol), "curved generator")
        p, q = sorted([frame_inv.multVec(v) for v in ends(e)], key=lambda v: v.z)
        require(
            abs(p.z - z0) <= tol and (p + dz - q).Length <= tol, "non-axial generator"
        )
    return result


def sections(faces, planes, i, j, inv, h, tol):
    a, b = faces[i], faces[j]
    floor = None
    walls = {}
    if len(a.Wires) != len(b.Wires):
        require(len(a.Wires) == 1 and len(b.Wires) == 2, "unsupported pocket set")
        disks = [
            k
            for k in planes
            if len(faces[k].Edges) == 1 and faces[k].Edges[0].isClosed()
        ]
        require(len(disks) == 1, "missing unique floor")
        floor = disks[0]
        disk = faces[floor]
        z = inv.multVec(disk.CenterOfMass).z
        require(
            tol < z < h - tol and disk.normalAt(0, 0).dot(b.normalAt(0, 0)) > 0,
            "invalid floor",
        )
        for k, f in enumerate(faces):
            if k != floor and any(e.isSame(disk.Edges[0]) for e in f.Edges):
                kind, *values = wall_section(f, disk, b, inv, h - z, tol, z)
                require(kind == "circle", "noncircular pocket")
                walls[k] = ["blind", *values, h - z]
        require(len(walls) == 1, "missing pocket wall")
    for k, f in enumerate(faces):
        if k not in (i, j, floor) and k not in walls:
            walls[k] = wall_section(f, a, b, inv, h, tol)
    return walls, floor


def detect(shape, tol):
    faces = shape.Faces
    require(len(shape.Shells) == 1, "enclosed cavities are unsupported")
    planes = [i for i, f in enumerate(faces) if plane(f, tol)]
    for i in planes:
        a = faces[i]
        if not all(line(e, tol) for e in a.OuterWire.Edges):
            continue
        placement = frame(a, tol)
        inv = placement.inverse()
        for j in planes:
            if i == j:
                continue
            b = faces[j]
            h = inv.multVec(b.CenterOfMass).z
            if h <= tol or not all(line(e, tol) for e in b.OuterWire.Edges):
                continue
            if any(abs(inv.multVec(v.Point).z - h) > tol for v in b.Vertexes):
                continue
            if a.normalAt(0, 0).dot(b.normalAt(0, 0)) >= 0:
                continue
            try:
                walls, floor = sections(faces, planes, i, j, inv, h, tol)
            except ValueError:
                continue
            if len(walls) == len(a.Edges) + (floor is not None) == len(b.Edges):
                return placement, h, i, j, walls, floor
    raise ValueError("no complete planar extrusion with matching axial walls")


def provenance(body, i, j, walls, floor):
    sources = {f"wall-{k}": k for k in walls}
    regions = {k: [] for k in [i, j, *walls]}
    if floor is not None:
        regions[floor] = []
    for index, region in enumerate(body["boundary_regions"]):
        lineage = region["lineage"]
        role = lineage["role"]
        if role == "blind_floor":
            face = floor
        elif role in ("cap_start", "cap_end"):
            face = i if role == "cap_start" else j
        else:
            face = sources[lineage["sketch_entity_id"].split("#")[0]]
        regions[face].append(index)
    require(all(regions.values()), "unmapped STEP face")
    return regions


def reference_volume(shape, i, placement, h, walls):
    # OCCT's default mass integration may underresolve rational surfaces.
    if not any(f.Surface.TypeId == "Part::GeomBSplineSurface" for f in shape.Faces):
        return shape.Volume, "occt"
    face = shape.Faces[i]
    inv = placement.inverse()
    parts = []
    for wire in face.Wires:
        if len(wire.Edges) == 1:
            continue
        points = [inv.multVec(v.Point) for v in wire.OrderedVertexes]
        area = (
            abs(
                fsum(
                    p.x * q.y - q.x * p.y
                    for p, q in zip(points, points[1:] + points[:1])
                )
            )
            / 2
        )
        parts.append(area * h * (1 if wire.isSame(face.OuterWire) else -1))
    for kind, x, y, r, *rest in walls.values():
        if kind in ("circle", "blind"):
            parts.append(-pi * r * r * (rest[0] if rest else h))
    return fsum(parts), "recognized_sections"


def reconstruct(source, dest, builder):
    require(not dest.exists() and not dest.is_symlink(), "output already exists")
    require(source.suffix.lower() in (".step", ".stp"), "expected a STEP file")
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    shape = Part.read(str(source.resolve()))
    audit = inventory(shape)
    tol = audit["max_occt_tolerance_mm"]
    placement, h, i, j, walls, floor = detect(shape, tol)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        result = Path(tmp) / "candidate"
        args = [str(builder.resolve()), str(result), "step-" + digest, str(h)]
        for k, (kind, *values) in walls.items():
            args.extend([kind, f"wall-{k}", *map(str, values)])
        output = subprocess.check_output(args, text=True)
        quantum, approx, native_volume, x, y, z = map(float, output.split())
        require(
            0 < tol <= approx, "source tolerance exceeds native approximation budget"
        )
        data = json.loads((result / "feature.json").read_text())
        regions = provenance(data["body"], i, j, walls, floor)
        native = Part.read(str(result / "local.step"))
        require(
            native.isValid() and native.isClosed() and len(native.Solids) == 1,
            "invalid native round trip",
        )
        native.Placement = placement.multiply(native.Placement)
        # Numerical acceptance checks only. OCCT booleans are independent of the planner.
        budget = shape.Area * (tol + quantum)
        volume, method = reference_volume(shape, i, placement, h, walls)
        residual = [abs(volume - native_volume)]
        for left, right in ((shape, native), (native, shape)):
            delta = left.cut(right)
            require(
                not delta.isNull() and delta.isValid(), "inconclusive boolean check"
            )
            residual.append(sum(abs(s.Volume) for s in delta.Solids))
        require(
            sum(residual) <= budget,
            f"round trip material mismatch {residual} budget {budget} {source} {method}",
        )
        native.exportStep(str(result / "world.step"))
        require(
            hashlib.sha256(source.read_bytes()).hexdigest() == digest, "source changed"
        )
        report = dict(
            source_sha256=digest,
            local_to_world=list(placement.toMatrix().A),
            face_to_boundary_regions=regions,
            parents=len(data["body"]["parents"]),
            native_volume_mm3=native_volume,
            raw_native_occt_volume_mm3=native.Volume,
            native_world_centroid_mm=list(placement.multVec(FreeCAD.Vector(x, y, z))),
            source_volume_mm3=volume,
            source_volume_method=method,
            raw_occt_volume_mm3=shape.Volume,
            volume_budget_mm3=budget,
            absolute_volume_difference_mm3=residual[0],
            missing_mm3=residual[1],
            extra_mm3=residual[2],
            occt=Part.OCC_VERSION,
            freecad=FreeCAD.Version(),
            source_tolerance_mm=tol,
        )
        (result / "audit.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n"
        )
        result.rename(dest)
        return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument(
        "--builder", type=Path, default=Path("target/iter/examples/step_section")
    )
    args = parser.parse_args()
    print(json.dumps(reconstruct(args.source, args.dest, args.builder), indent=2))
