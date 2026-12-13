"""Triangulated segmentation input. Never used as the material geometry."""

from step_inventory import Part, inventory
from collections import Counter
import argparse
from pathlib import Path
import json
import hashlib


def surface(source, dest, deflection):
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    shape = Part.read(str(source.resolve()))
    audit = inventory(shape)
    if len(shape.Shells) != 1 or not deflection > 0:
        raise ValueError("need a single shell and positive deflection")
    shape.tessellate(deflection)
    vertices = {}
    triangles = []
    owners = []
    edges = Counter()
    for face_id, face in enumerate(shape.Faces):
        points, facets = face.tessellate(deflection)
        if not facets:
            raise ValueError("unmeshed face")
        for facet in facets:
            tri = tuple(
                vertices.setdefault(tuple(points[i]), len(vertices) + 1) for i in facet
            )
            if len(set(tri)) < 3:
                raise ValueError("collapsed triangle")
            edges.update(zip(tri, tri[1:] + tri[:1]))
            triangles.append(tri)
            owners.append(face_id)
    if any(n != 1 or edges[b, a] != 1 for (a, b), n in edges.items()):
        raise ValueError("open seam or inconsistent winding")
    genus = (2 - len(vertices) + len(edges) // 2 - len(triangles)) // 2
    dest.mkdir()
    with (dest / "surface.obj").open("w") as out:
        for p in vertices:
            print("v", *p, file=out)
        for t in triangles:
            print("f", *t, file=out)
    (dest / "faces.json").write_text(
        json.dumps(
            dict(
                source_sha256=digest,
                genus=genus,
                triangle_to_face=owners,
                deflection_mm=deflection,
                source_tolerance_mm=audit["max_occt_tolerance_mm"],
            )
        )
    )
    return genus, len(triangles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--deflection", type=float, required=True)
    args = parser.parse_args()
    print(surface(args.source, args.dest, args.deflection))
