"""AP214 compatibility view: full restrictions of native C0 parent faces.

Group rectangular runs without crossing design identity. Split only loop
edges at neighbouring patch corners. Keep the oriented physical trim curves.
"""

from collections import defaultdict
import json
from math import ulp
from src.exact.bernstein import Q
from src.nurbs_body.compiled import boundary_faces
from src.exact.box_bounds import same
import numpy as np
from src.exact.support import aligned, exchange, lower, segment, support


def patches(body):
    from src.exact.clamped import knot

    counts = {
        p["id"]: [(n - 1) // d for n, d in zip(p["shape"], p["degrees"])]
        for p in body["parents"]
    }
    groups = defaultdict(dict)
    for item, f in boundary_faces(body):
        r = item["region"]
        lineage = json.dumps(item["lineage"], sort_keys=True, separators=(",", ":"))
        key = r["parent"], r["axis"], r["upper"], item["feature"] + ":" + lineage
        groups[key][tuple(tuple(x[0]) for x in r["domain"])] = f
    for (pid, axis, hi, name), faces in groups.items():
        # Use the actual knot indices: missing strips must not be joined.
        rows, cols = (
            {tuple(knot(j, n)): j for j in range(n)}
            for i, n in enumerate(counts[pid])
            if i != axis
        )
        sign = -1 if bool(hi) == (axis == 1) else 1
        left = {(sign * rows[a], cols[b]): f for (a, b), f in faces.items()}
        while left:
            i, j = min(left)
            n = i + 1
            while (n, j) in left and aligned(left[n - 1, j], left[n, j]):
                n += 1
            m = j + 1
            while all(
                (u, m) in left
                and aligned(left[u, m - 1].swapaxes(0, 1), left[u, m].swapaxes(0, 1))
                for u in range(i, n)
            ):
                m += 1
            p, q, _ = left[i, j].shape
            strips = []
            for u in range(i, n):
                row = np.concatenate(
                    [left.pop((u, v))[:, int(v > j) :] for v in range(j, m)], axis=1
                )
                if strips and not np.array_equal(strips[-1][-1], row[0]):
                    raise ValueError("discontinuous surface")
                strips.append(row[int(u > i) :])
            yield name, np.concatenate(strips), p - 1, q - 1


def step_number(x):
    s = repr(float(x)).upper()
    return s.replace("E", ".E") if "." not in s else s


def sequence(parts):
    return "(" + ",".join(parts) + ")"


def knots(n, p):
    k = (n - 1) // p
    return sequence(map(str, [p + 1] + [p] * (k - 1) + [p + 1])), sequence(
        str(i) + "." for i in range(k + 1)
    )


def step(body, *, compact=True):
    """Use the bounded exchange preset or request the original full degrees."""
    lines = []
    points = {}
    vertices = {}
    edges = {}
    closed = set()

    def add(text):
        ref = f"#{len(lines) + 1}"
        lines.append(ref + " = " + text + ";")
        return ref

    def point(p):
        key = tuple(x / p[3] for x in p[:3])
        if key not in points:
            points[key] = add(
                "CARTESIAN_POINT(''," + sequence(map(step_number, key)) + ")"
            )
        return points[key]

    def vertex(p):
        v = point(p)
        if v not in vertices:
            vertices[v] = add(f"VERTEX_POINT('',{v})")
        return vertices[v]

    def weights(row):
        return sequence(map(step_number, row[:, 3]))

    def poles(row):
        return sequence(map(point, row))

    def key(a):
        return tuple(a[:3] / a[3])

    corners = set()

    def chain(row, d):
        start = 0
        for i in range(d, len(row), d):
            if not compact or key(row[i]) in corners:
                yield row[start : i + 1], d
                start = i
        if start != len(row) - 1:
            raise ValueError("incomplete loop")

    def edge(p, d):
        a, b = vertex(p[0]), vertex(p[-1])
        if (a, b) in closed or (a, b) in edges or a == b:
            raise ValueError("invalid edge incidence")
        if (b, a) in edges:
            ref, other, e = edges.pop((b, a))
            if (len(p) - 1) // d != (len(other) - 1) // e or not all(
                same(p[i : i + d + 1, None], other[::-1][j : j + e + 1, None])
                for i, j in zip(
                    range(0, len(p) - 1, d), range(0, len(other) - 1, e), strict=True
                )
            ):
                raise ValueError("unequal edge curves")
            closed.update(((a, b), (b, a)))
            sense = "F"
        else:
            original = p, d
            if compact and segment(p):
                p, d = p[[0, -1]], 1
            elif compact:
                p, d = lower(p, d)
                p, d = exchange(p, d, envelope)
            mult, values = knots(len(p), d)
            curve = add(
                f"(BOUNDED_CURVE() B_SPLINE_CURVE({d},{poles(p)},.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({mult},{values},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({weights(p)}) REPRESENTATION_ITEM(''))"
            )
            ref = add(f"EDGE_CURVE('',{a},{b},{curve},.T.)")
            edges[a, b] = ref, *original
            sense = "T"
        return add(f"ORIENTED_EDGE('',*,*,{ref},.{sense}.)")

    def face(name, net, p, q):
        path = []
        for row, d in (
            (net[:, 0], p),
            (net[-1], q),
            (net[::-1, -1], p),
            (net[0, ::-1], q),
        ):
            path.extend(edge(poles, degree) for poles, degree in chain(row, d))
        if compact:
            net, p, q = support(net, p, q)
            if min(p, q) > 16:
                raise ValueError("two high degrees in STEP face")
            net, p = exchange(net, p, envelope)
            net, q = exchange(net.swapaxes(0, 1), q, envelope)
            net = net.swapaxes(0, 1)
        loop = add("EDGE_LOOP(''," + sequence(path) + ")")
        bound = add(f"FACE_OUTER_BOUND('',{loop},.T.)")
        if (p, q) == (0, 0):
            v = net[..., :3] / net[..., 3:]
            x = v[1, 0] - v[0, 0]
            y = v[0, 1] - v[0, 0]
            z = [
                x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
                for i in range(3)
            ]
            normal = add("DIRECTION(''," + sequence(map(step_number, z)) + ")")
            ax = add("DIRECTION(''," + sequence(map(step_number, x)) + ")")
            placement = add(f"AXIS2_PLACEMENT_3D('',{point(net[0, 0])},{normal},{ax})")
            surface = add(f"PLANE('',{placement})")
        else:
            a, u = knots(len(net), p)
            b, v = knots(net.shape[1], q)
            ps, ws = sequence(map(poles, net)), sequence(map(weights, net))
            surface = add(
                f"(BOUNDED_SURFACE() B_SPLINE_SURFACE({p},{q},{ps},.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({a},{b},{u},{v},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({ws}) REPRESENTATION_ITEM('') SURFACE())"
            )
        label = name.replace("'", "''")
        return add(f"ADVANCED_FACE('{label}',({bound}),{surface},.T.)")

    parts = list(patches(body))
    scale = max(abs(v[..., :3] / v[..., 3:]).max() for _, v, _, _ in parts)
    envelope = Q(ulp(float(scale)))
    for _, v, _, _ in parts:
        corners.update(key(v[i, j]) for i in (0, -1) for j in (0, -1))
    faces = sequence(face(*part) for part in parts)
    if edges or not closed:
        raise ValueError("open shell")
    shell = add(f"CLOSED_SHELL('',{faces})")
    solid = add(f"MANIFOLD_SOLID_BREP('SolidCraft boundary',{shell})")
    origin = add("CARTESIAN_POINT('',(0.,0.,0.))")
    z = add("DIRECTION('',(0.,0.,1.))")
    x = add("DIRECTION('',(1.,0.,0.))")
    axis = add(f"AXIS2_PLACEMENT_3D('',{origin},{z},{x})")
    mm = add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))")
    angle = add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))")
    sr = add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())")
    tol = add(
        f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),{mm},'distance_accuracy_value','confusion accuracy')"
    )
    ctx = add(
        f"(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({tol})) GLOBAL_UNIT_ASSIGNED_CONTEXT(({mm},{angle},{sr})) REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))"
    )
    app = add(
        "APPLICATION_CONTEXT('core data for automotive mechanical design processes')"
    )
    add(
        f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})"
    )
    pc = add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
    prod = add(f"PRODUCT('SolidCraft boundary','SolidCraft boundary','',({pc}))")
    form = add(f"PRODUCT_DEFINITION_FORMATION('','',{prod})")
    dc = add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
    definition = add(f"PRODUCT_DEFINITION('design','',{form},{dc})")
    shape = add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    rep = add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',({axis},{solid}),{ctx})")
    add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{rep})")
    add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({prod}))")
    return (
        """ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('SolidCraft rational boundary'),'2;1');
FILE_NAME('SolidCraft boundary','1970-01-01T00:00:00Z',('SolidCraft'),('SolidCraft'),'SolidCraftTrivariate','SolidCraft','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));
ENDSEC;
DATA;
"""
        + "\n".join(lines)
        + "\nENDSEC;\nEND-ISO-10303-21;\n"
    )
