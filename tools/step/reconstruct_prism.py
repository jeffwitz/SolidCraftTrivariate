"""Reconstruct an analytical STEP extrusion in its own local frame."""

from step_inventory import FreeCAD, Part, inventory
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

PLANE = "Part::GeomPlane"
LINE = "Part::GeomLine"
CIRCLE = "Part::GeomCircle"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def ends(edge):
    return [v.Point for v in edge.Vertexes]


def frame(face):
    lines = [e for e in face.OuterWire.Edges if e.Curve.TypeId == LINE]
    require(lines, "need a polygonal outer loop")
    a, b = ends(max(lines, key=lambda e: e.Length))
    z = -face.normalAt(0, 0)
    x = (b - a).normalize()
    rot = FreeCAD.Rotation(x, z.cross(x), z, "ZXY")
    inv = rot.inverted()
    corners = [inv.multVec(v.Point - a) for v in face.Vertexes]
    offset = FreeCAD.Vector(min(v.x for v in corners), min(v.y for v in corners), 0)
    return FreeCAD.Placement(a + rot.multVec(offset), rot)


def wall_section(wall, start, end, frame_inv, h, tol):
    lower = [e for e in start.Edges if any(e.isSame(w) for w in wall.Edges)]
    upper = [e for e in end.Edges if any(e.isSame(w) for w in wall.Edges)]
    require(len(lower) == len(upper) == 1, "wall must reach both caps once")
    a, b = lower[0], upper[0]
    kind = a.Curve.TypeId
    require(kind == b.Curve.TypeId and len(wall.Wires) == 1, "unmatched wall profiles")
    lo, hi = [[frame_inv.multVec(v) for v in ends(e)] for e in (a, b)]
    dz = FreeCAD.Vector(0, 0, h)
    if kind == LINE:
        require(
            wall.Surface.TypeId == PLANE and len(lo) == len(hi) == 2, "nonplanar wall"
        )
        require(
            all(min((p + dz - q).Length for q in hi) <= tol for p in lo),
            "tapered profile",
        )
        result = ["line", lo[0].x, lo[0].y, lo[1].x, lo[1].y]
        count = 2
    else:
        require(
            kind == CIRCLE and a.isClosed() and b.isClosed(), "only complete circles"
        )
        require(wall.Surface.TypeId == "Part::GeomCylinder", "noncylindrical bore")
        ca, cb = [frame_inv.multVec(e.Curve.Location) for e in (a, b)]
        require(
            (ca + dz - cb).Length <= tol
            and abs(a.Curve.Radius - b.Curve.Radius) <= tol,
            "unequal bore",
        )
        result = ["circle", ca.x, ca.y, a.Curve.Radius]
        count = 1
    sides = [e for e in wall.Edges if not (a.isSame(e) or b.isSame(e))]
    require(len(sides) == count, "split or missing axial wall edges")
    for e in sides:
        require(e.Curve.TypeId == LINE, "curved generator")
        p, q = sorted([frame_inv.multVec(v) for v in ends(e)], key=lambda v: v.z)
        require(abs(p.z) <= tol and (p + dz - q).Length <= tol, "non-axial generator")
    return result


def detect(shape, tol):
    faces = shape.Faces
    require(len(shape.Shells) == 1, "enclosed cavities are unsupported")
    planes = [i for i, f in enumerate(faces) if f.Surface.TypeId == PLANE]
    for i in planes:
        a = faces[i]
        if not all(e.Curve.TypeId == LINE for e in a.OuterWire.Edges):
            continue
        placement = frame(a)
        inv = placement.inverse()
        for j in planes:
            if i >= j:
                continue
            b = faces[j]
            h = inv.multVec(b.CenterOfMass).z
            if h <= tol or len(a.Wires) != len(b.Wires):
                continue
            if any(abs(inv.multVec(v.Point).z - h) > tol for v in b.Vertexes):
                continue
            if a.normalAt(0, 0).dot(b.normalAt(0, 0)) >= 0:
                continue
            try:
                walls = {
                    k: wall_section(f, a, b, inv, h, tol)
                    for k, f in enumerate(faces)
                    if k not in (i, j)
                }
            except ValueError:
                continue
            if len(walls) == len(a.Edges) == len(b.Edges):
                return placement, h, i, j, walls
    raise ValueError("no complete planar extrusion with matching axial walls")


def provenance(body, i, j, walls):
    sources = {f"wall-{k}": k for k in walls}
    regions = {k: [] for k in [i, j, *walls]}
    for index, region in enumerate(body["boundary_regions"]):
        lineage = region["lineage"]
        role = lineage["role"]
        if role in ("cap_start", "cap_end"):
            face = i if role == "cap_start" else j
        else:
            face = sources[lineage["sketch_entity_id"].split("#")[0]]
        regions[face].append(index)
    require(all(regions.values()), "unmapped STEP face")
    return regions


def reconstruct(source, dest, builder):
    require(not dest.exists() and not dest.is_symlink(), "output already exists")
    require(source.suffix.lower() in (".step", ".stp"), "expected a STEP file")
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    shape = Part.read(str(source.resolve()))
    audit = inventory(shape)
    tol = audit["max_occt_tolerance_mm"]
    placement, h, i, j, walls = detect(shape, tol)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        result = Path(tmp) / "candidate"
        args = [str(builder.resolve()), str(result), "step-" + digest, str(h)]
        for k, (kind, *values) in walls.items():
            args.extend([kind, f"wall-{k}", *map(str, values)])
        output = subprocess.check_output(args, text=True)
        quantum, approx = map(float, output.split())
        require(
            0 < tol <= approx, "source tolerance exceeds native approximation budget"
        )
        data = json.loads((result / "feature.json").read_text())
        regions = provenance(data["body"], i, j, walls)
        native = Part.read(str(result / "local.step"))
        require(
            native.isValid() and native.isClosed() and len(native.Solids) == 1,
            "invalid native round trip",
        )
        native.Placement = placement.multiply(native.Placement)
        # Numerical acceptance checks only. OCCT booleans are independent of the planner.
        budget = shape.Area * (tol + quantum)
        residual = [abs(shape.Volume - native.Volume)]
        for left, right in ((shape, native), (native, shape)):
            delta = left.cut(right)
            require(
                not delta.isNull() and delta.isValid(), "inconclusive boolean check"
            )
            residual.append(sum(abs(s.Volume) for s in delta.Solids))
        require(sum(residual) <= budget, "round trip material mismatch")
        native.exportStep(str(result / "world.step"))
        require(
            hashlib.sha256(source.read_bytes()).hexdigest() == digest, "source changed"
        )
        report = dict(
            source_sha256=digest,
            local_to_world=list(placement.toMatrix().A),
            face_to_boundary_regions=regions,
            parents=len(data["body"]["parents"]),
            native_volume_mm3=native.Volume,
            source_volume_mm3=shape.Volume,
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
