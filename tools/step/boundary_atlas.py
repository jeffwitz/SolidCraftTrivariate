"""Fill a cubical boundary chart without reconstructing CAD operations."""

from step_inventory import Part, inventory
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import tempfile

BINARY = Path("target/iter/examples/step_atlas")
ENDS = (0, 2)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def determinant(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def diff(a, b):
    return tuple(x - y for x, y in zip(a, b))


def injective(net):
    # Precondition by the three corner chords. Bound each column of
    # I - A^-1 DF in the 1-norm by convexity over its Bernstein controls.
    base = net[0, 0, 0]
    axes = [diff(net[p], base) for p in [(2, 0, 0), (0, 2, 0), (0, 0, 2)]]
    det = determinant(*axes)
    require(det > 0, "invalid corner frame")
    for p in net:
        for i in range(3):
            if p[i] == 2:
                continue
            q = list(p)
            q[i] += 1
            d = diff(net[tuple(q)], net[p])
            e = diff([2 * x for x in d], axes[i])
            bound = sum(
                abs(determinant(*[e if k == j else axes[k] for k in range(3)]))
                for j in range(3)
            )
            require(bound < det, "global injectivity inconclusive")


def fill(net):
    """Trivariate Boolean sum of the three endpoint projections at Q2."""
    require(len(net) == 26, "incomplete cubical boundary")
    for p in net:
        net[p] = tuple(8 * x for x in net[p])
    net[1, 1, 1] = tuple(
        sum(net[p][i] * {1: 4, 2: -2, 3: 1}[3 - p.count(1)] for p in net) // 8
        for i in range(3)
    )
    injective(net)


def corners(shape, scale):
    def point(v):
        return tuple(round(x * scale) for x in v)

    graph = {point(v.Point): set() for v in shape.Vertexes}
    require(
        len(graph) == 8 and len(shape.Edges) == 12, "need a cubical boundary layout"
    )
    for edge in shape.Edges:
        a, b = [point(v.Point) for v in edge.Vertexes]
        graph[a].add(b)
        graph[b].add(a)
    require(all(len(s) == 3 for s in graph.values()), "invalid boundary valence")
    start = min(graph)
    adjacent = sorted(graph[start])
    if determinant(*(diff(p, start) for p in adjacent)) < 0:
        adjacent.reverse()

    def distance(src):
        levels = {src: 0}
        queue = [src]
        for p in queue:
            for next_point in graph[p] - levels.keys():
                levels[next_point] = levels[p] + 1
                queue.append(next_point)
        require(len(levels) == 8, "disconnected graph")
        return levels

    depth = distance(start)
    distances = list(map(distance, adjacent))
    labels = {
        v: tuple(2 * int(dist[v] < depth[v]) for dist in distances) for v in graph
    }
    require(len(set(labels.values())) == 8, "invalid cube labeling")
    return point, labels


def face_controls(face, point, labels):
    require(len(face.Wires) == 1 and len(face.Edges) == 4, "expected a full quad")
    if face.Surface.TypeId == "Part::GeomPlane":
        require(
            all(e.Curve.TypeId == "Part::GeomLine" for e in face.Edges), "trimmed plane"
        )
        quad = [v.Point for v in face.OuterWire.OrderedVertexes]
        poles = [
            [
                (
                    quad[0] * (2 - i) * (2 - j)
                    + quad[1] * i * (2 - j)
                    + quad[2] * i * j
                    + quad[3] * (2 - i) * j
                )
                * 0.25
                for j in range(3)
            ]
            for i in range(3)
        ]
    else:
        s = face.Surface
        require(
            s.TypeId == "Part::GeomBSplineSurface" and max(s.UDegree, s.VDegree) <= 2,
            "need polynomial Q2 patch",
        )
        # A tensor face must be bounded by four isoparametric trims.
        # Compare in physical coordinates, not in arbitrary UV units.
        sides = set()
        for edge in face.Edges:
            curve, first, last = face.curveOnSurface(edge)
            samples = curve.toBSpline(first, last).getPoles()
            matches = []
            for k, value in enumerate(face.ParameterRange):
                if all(
                    point(s.value(p.x, p.y))
                    == point(s.value(value, p.y) if k < 2 else s.value(p.x, value))
                    for p in samples
                ):
                    matches.append(k)
            require(len(matches) == 1, "non-isoparametric trim")
            sides.add(matches[0])
        require(len(sides) == 4, "incomplete patch boundary")
        s.segment(*face.ParameterRange)
        require(
            s.NbUKnots == s.NbVKnots == 2 and len(set(sum(s.getWeights(), []))) == 1,
            "unsupported rational or multispan patch",
        )
        s.increaseDegree(2, 2)
        poles = s.getPoles()
    vertices = {point(v.Point) for v in face.Vertexes}
    require(
        {point(poles[i][j]) for i, j in product(ENDS, repeat=2)} == vertices,
        "trimmed patch",
    )
    origin = labels[point(poles[0][0])]
    u = diff(labels[point(poles[2][0])], origin)
    v = diff(labels[point(poles[0][2])], origin)
    require(sum(map(abs, u)) == sum(map(abs, v)) == 2 and u != v, "invalid face axes")
    for i, j in product(range(3), repeat=2):
        key = tuple(origin[k] + (i * u[k] + j * v[k]) // 2 for k in range(3))
        yield key, point(poles[i][j])


def reconstruct(shape, scale, identity):
    point, labels = corners(shape, scale)
    net = {}
    regions = []
    for index, face in enumerate(shape.Faces):
        patch = dict(face_controls(face, point, labels))
        for key, value in patch.items():
            require(net.setdefault(key, value) == value, "incompatible shared trace")
        axis, side = next(
            (k, x) for k, x in product(range(3), ENDS) if all(p[k] == x for p in patch)
        )
        region = dict(
            parent=identity, axis=axis, upper=bool(side), domain=[[[0, 1], [1, 1]]] * 2
        )
        name = f"face-{index}"
        regions.append(
            dict(
                region=region,
                feature=name,
                lineage=dict(operation_id=identity, role="boundary"),
                metadata={},
            )
        )
    fill(net)
    parent = dict(
        id=identity,
        degrees=[2] * 3,
        shape=[3] * 3,
        knots=[[[0, 1]] * 3 + [[1, 1]] * 3] * 3,
        controls=[[*net[p], 8 * scale] for p in sorted(net)],
    )
    return dict(
        schema="native_nurbs_body_v1",
        parents=[parent],
        interfaces=[],
        embedded_edges=[],
        boundary_regions=regions,
    )


def convert(source, dest, binary=BINARY):
    require(not dest.exists() and not dest.is_symlink(), "existing output")
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    shape = Part.read(str(source.resolve()))
    audit = inventory(shape)
    require(
        len(shape.Shells) == 1 and len(shape.Faces) == 6,
        "needs multiblock segmentation",
    )
    n, d, limit = subprocess.check_output([binary, "--quantum"], text=True).split()
    n, d = int(n), int(d)
    require(
        0 < audit["max_occt_tolerance_mm"] <= float(limit),
        "source tolerance outside budget",
    )
    require(d % n == 0, "unsupported quantum")
    body = reconstruct(shape, d // n, "step-" + digest)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        folder = Path(tmp) / "atlas"
        folder.mkdir()
        path = folder / "body.json"
        path.write_text(json.dumps(body))
        back = folder / "world.step"
        subprocess.run([binary, path, back], check=True)
        rebuilt = Part.read(str(back))
        require(
            rebuilt.isValid() and len(rebuilt.Solids) == 1, "invalid exported atlas"
        )
        errors = []
        for a, b in [(shape, rebuilt), (rebuilt, shape)]:
            delta = a.cut(b)
            require(
                not delta.isNull() and delta.isValid(), "inconclusive material audit"
            )
            errors.append(sum(abs(s.Volume) for s in delta.Solids))
        require(
            sum(errors) <= shape.Area * (audit["max_occt_tolerance_mm"] + n / d),
            "material mismatch",
        )
        require(
            hashlib.sha256(source.read_bytes()).hexdigest() == digest, "source changed"
        )
        (folder / "audit.json").write_text(
            json.dumps(
                dict(
                    source_sha256=digest,
                    missing_mm3=errors[0],
                    extra_mm3=errors[1],
                    faces=[r["feature"] for r in body["boundary_regions"]],
                )
            )
        )
        folder.rename(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    convert(args.source, args.dest)
