"""Read-only STEP intake diagnostic. Run with FreeCAD's Python environment."""

# FreeCAD initializes the embedded interpreter. Import it before Part and other bindings.
import FreeCAD
import Part

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path


def inventory(shape):
    if shape.ShapeType != "Solid" or not shape.Shells:
        raise ValueError("expected one solid")
    if not shape.isValid() or not shape.isClosed():
        raise ValueError("invalid or open boundary")
    volume = shape.Volume
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("expected positive finite volume")
    shells = [
        shell_inventory(shell, shell.isSame(shape.Solids[0].OuterShell))
        for shell in shape.Shells
    ]
    if sum(s["outer"] for s in shells) != 1:
        raise ValueError("ambiguous outer shell")
    return dict(
        volume_mm3=volume, max_occt_tolerance_mm=shape.getTolerance(1), shells=shells
    )


def shell_inventory(shape, outer):
    if not shape.isClosed():
        raise ValueError("open shell")
    edges = shape.Edges
    vertices = shape.Vertexes
    buckets = defaultdict(list)
    for i, edge in enumerate(edges):
        if edge.Degenerated:
            raise ValueError("degenerate boundary edge")
        buckets[edge.hashCode()].append(i)
    uses = defaultdict(list)
    faces = []
    for i, face in enumerate(shape.Faces):
        loops = []
        for wire in face.Wires:
            loop = []
            for edge in wire.OrderedEdges:
                # A hash is only an accelerator. OCCT identity resolves collisions.
                ids = [j for j in buckets[edge.hashCode()] if edges[j].isSame(edge)]
                if len(ids) != 1 or edge.Orientation not in ("Forward", "Reversed"):
                    raise ValueError("unresolved oriented edge")
                sign = 1 if edge.Orientation == "Forward" else -1
                uses[ids[0]].append((i, sign))
                loop.append(sign * (ids[0] + 1))
            if not loop:
                raise ValueError("empty wire")
            loops.append(loop)
        faces.append(
            dict(
                face=i,
                surface=face.Surface.TypeId,
                orientation=face.Orientation,
                planar_candidate=face.findPlane() is not None,
                area_mm2=face.Area,
                loops=loops,
            )
        )
    if any(sorted(s for _, s in uses[j]) != [-1, 1] for j in range(len(edges))):
        raise ValueError("edge without two opposite uses")
    # A trimmed face with h inner wires contributes 1-h to Euler characteristic.
    chi = len(vertices) - len(edges) + sum(2 - len(f["loops"]) for f in faces)
    if chi > 2 or chi % 2:
        raise ValueError("inconsistent shell Euler characteristic")
    return dict(
        outer=outer,
        vertices=len(vertices),
        edges=len(edges),
        genus=(2 - chi) // 2,
        surfaces=dict(Counter(f["surface"] for f in faces)),
        faces=faces,
    )


def read_step(path):
    if path.suffix.lower() not in (".step", ".stp"):
        raise ValueError("expected STEP input")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    result = inventory(Part.read(str(path.resolve())))
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("STEP changed during inspection")
    return dict(
        source_sha256=digest, freecad=FreeCAD.Version(), occt=Part.OCC_VERSION, **result
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    data = read_step(args.step)
    with args.report.open("x", encoding="utf-8") as out:
        out.write(json.dumps(data, indent=2, allow_nan=False) + "\n")
