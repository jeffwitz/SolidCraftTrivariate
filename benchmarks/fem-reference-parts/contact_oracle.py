"""Independent check of a bounded line/circle contact on an XY extrusion.

An OCCT cut of two nearly coincident faces can be indeterminate. Rebuild
the declared polygonal operand and check it separately. The swept area
between each pair of corresponding straight segments is bounded by the
sum of the two unsigned triangle areas. Later unions and differences can
only mask that symmetric difference. This estimate does not need a cut
of coincident solids, nor an assumption about the sign of a displacement.
"""

from fractions import Fraction as Q
import json
from pathlib import Path
import shlex
import sys
import gmsh

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from check_placed_cells import contacts, boxes  # noqa: E402


def twice_area(a, b, c):
    return abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))


def verify(lines, cylinders, file):
    # All bounds, line witnesses and circle identities in the operand clock.
    moved = contacts(file)
    for line in file.read_text().splitlines():
        bits = shlex.split(line)
        a, b = lines[bits[1]]
        if [*a, *b] != list(map(Q, bits[4:8])):
            raise ValueError("contact not on the identified source line")
        f = cylinders[bits[2].split("/")[0]]
        cx, cy, _ = map(Q, f["base"])
        r = Q(f["radius"])

        def dist(x, y):
            return (x - cx) ** 2 + (y - cy) ** 2 - r**2

        lo, hi = map(Q, bits[9:11])
        p = tuple(map(Q, bits[12:14]))
        if dist(*p) != 0:
            raise ValueError("placed point left its cylinder")

        def residual(t):
            x, y = [u + t * (v - u) for u, v in zip(a, b)]
            if (x - p[0]) ** 2 + (y - p[1]) ** 2 > Q(bits[17]):
                raise ValueError("understated displacement bound")
            return dist(x, y)

        if residual(lo) * residual(hi) > 0:
            raise ValueError("original root not bracketed")
    return moved


def path(f, features):
    name = f"feature-{f['id']}/"
    if f["type"] == "box":
        pts, z = boxes(f)
        line = [
            (name + str(i), u, v)
            for i, (u, v) in enumerate(zip(pts, pts[1:] + pts[:1]))
        ]
        return z, Q(f["height"]), line
    if f["type"] != "extrude" or f["extent"]["direction"] != "positive":
        raise ValueError("expected positive linear extrusion")
    sketch = features[f["sketch"]]
    plane = sketch["plane"]
    origin = {"name": "XY", "type": "origin"}
    if plane == origin:
        z = Q(0)
    elif plane.get("type") == "offset" and plane.get("base") == origin:
        z = Q(plane["distance"])
    else:
        raise ValueError("expected an XY offset")
    s = sketch["sketch"]
    pts = [tuple(map(Q, p["pos"])) for p in s["points"]]
    line = []
    for edge in s["curves"]:
        if edge["type"] != "line" or edge["construction"]:
            raise ValueError("expected a polygon")
        line.append(
            (
                name + f"sketch-{sketch['id']}/" + edge["id"],
                pts[edge["a"]],
                pts[edge["b"]],
            )
        )
    if any(v != u for (_, _, v), (_, u, _) in zip(line, line[1:] + line[:1])):
        raise ValueError("open polygon")
    return z, Q(f["extent"]["distance"]), line


def make(points, z, h):
    g = gmsh.model.occ
    ids = [g.addPoint(float(x), float(y), float(z)) for x, y in points]
    loop = g.addCurveLoop([g.addLine(a, b) for a, b in zip(ids, ids[1:] + ids[:1])])
    face = g.addPlaneSurface([loop])
    return [v for v in g.extrude([(2, face)], 0, 0, float(h)) if v[0] == 3]


def crossings(paths, a, b):
    # Every unchanged intersection remains on the original straight segment.
    # Otherwise a tiny contact displacement would bend the adjacent box too.
    def wedge(u, v):
        return u[0] * v[1] - u[1] * v[0]

    def delta(p, q):
        return tuple(x - y for x, y in zip(p, q))

    AB = delta(b, a)
    for _, _, polygon in paths.values():
        for _, c, d in polygon:
            CD = delta(d, c)
            det = wedge(AB, CD)
            if not det:
                continue
            u = wedge(delta(c, a), AB) / det
            t = wedge(delta(c, a), CD) / det
            if 0 < t < 1 and 0 <= u <= 1:
                yield t, tuple(x + t * y for x, y in zip(a, AB))


def placed_geometry(ops, paths, moved):
    g = gmsh.model.occ
    bound = Q(0)
    current = []
    for f in ops:
        if f["type"] == "sketch":
            continue
        if f["type"] == "cylinder":
            if f["axis"] != [0, 0, 1]:
                raise ValueError("expected a vertical cylinder")
            tool = [
                (
                    3,
                    g.addCylinder(
                        *[float(x) for x in f["base"]],
                        0,
                        0,
                        float(f["height"]),
                        float(f["radius"]),
                    ),
                )
            ]
        else:
            z, h, edges = paths[f["id"]]
            poly = []
            for key, a, b in edges:
                pair = [(a, a)]
                hits = moved.pop(key, [])
                if hits:
                    hits.extend(crossings(paths, a, b))
                for t, p in sorted(set(hits)):
                    pair.append((tuple(u + t * (v - u) for u, v in zip(a, b)), p))
                pair.append((b, b))
                for (u, p), (v, q) in zip(pair, pair[1:]):
                    bound += abs(h) * (twice_area(u, v, q) + twice_area(u, q, p)) / 2
                    poly.append(p)
            tool = make(poly, z, h)
        if not current and f["operation"] == "new_body":
            current = tool
        else:
            op = {"join": g.fuse, "cut": g.cut}[f["operation"]]
            current = op(current, tool)[0]
        # Positive operands may be separate until a later union. The final
        # component count and the two material cuts remain mandatory.
        if not current or any(dimension != 3 for dimension, _ in current):
            raise ValueError("expected a non-empty solid operand")
    if len(current) != 1:
        raise ValueError("expected one final component")
    if moved:
        raise ValueError("unused contact")
    return bound


def reconstruct(folder):
    data = json.loads((folder / "placed.timeline.json").read_text(), parse_float=Q)
    ops = [c["params"]["feature"] for c in data["script"]["commands"]]
    for f in ops:
        if f["type"] == "cylinder":
            for field in ("radius", "height"):
                f[field] = f[field].removesuffix("mm").strip()
    features = {f["id"]: f for f in ops}
    paths = {
        k: path(f, features)
        for k, f in features.items()
        if f["type"] not in ("sketch", "cylinder")
    }
    lines = {key: (u, v) for _, _, p in paths.values() for key, u, v in p}
    cyl = {f"feature-{k}": f for k, f in features.items() if f["type"] == "cylinder"}
    moved = verify(lines, cyl, folder / "placed.contacts.txt")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        bound = placed_geometry(ops, paths, moved)
        gmsh.model.occ.synchronize()
        if len(gmsh.model.getEntities(3)) != 1:
            raise ValueError("expected one closed solid")
        gmsh.write(str(folder / "adjusted.step"))
        return bound
    finally:
        gmsh.finalize()
