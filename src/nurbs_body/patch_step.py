"""AP214 compatibility view: full restrictions of native C0 parent faces.

Group rectangular runs without crossing design identity. Split only loop
edges at span boundaries so each adjacent face references the same edge.
"""

from collections import defaultdict
import json
from src.nurbs_body.compiled import boundary_faces
from src.exact.box_bounds import same
import numpy as np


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
            while (n, j) in left and np.array_equal(left[n - 1, j][-1], left[n, j][0]):
                n += 1
            m = j + 1
            while all(
                (u, m) in left
                and np.array_equal(left[u, m - 1][:, -1], left[u, m][:, 0])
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


def step(body):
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

    def edge(p):
        a, b = vertex(p[0]), vertex(p[-1])
        if (a, b) in closed or (a, b) in edges or a == b:
            raise ValueError("invalid edge incidence")
        if (b, a) in edges:
            ref, other = edges.pop((b, a))
            if not same(p[:, None], other[::-1, None]):
                raise ValueError("unequal edge curves")
            closed.update(((a, b), (b, a)))
            sense = "F"
        else:
            d = len(p) - 1
            curve = add(
                f"(BOUNDED_CURVE() B_SPLINE_CURVE({d},{poles(p)},.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({d + 1},{d + 1}),(0.,1.),.PIECEWISE_BEZIER_KNOTS.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({weights(p)}) REPRESENTATION_ITEM(''))"
            )
            ref = add(f"EDGE_CURVE('',{a},{b},{curve},.T.)")
            edges[a, b] = ref, p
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
            path.extend(edge(row[i : i + d + 1]) for i in range(0, len(row) - 1, d))
        loop = add("EDGE_LOOP(''," + sequence(path) + ")")
        bound = add(f"FACE_OUTER_BOUND('',{loop},.T.)")
        a, u = knots(len(net), p)
        b, v = knots(net.shape[1], q)
        ps, ws = sequence(map(poles, net)), sequence(map(weights, net))
        surface = add(
            f"(BOUNDED_SURFACE() B_SPLINE_SURFACE({p},{q},{ps},.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({a},{b},{u},{v},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({ws}) REPRESENTATION_ITEM('') SURFACE())"
        )
        label = name.replace("'", "''")
        return add(f"ADVANCED_FACE('{label}',({bound}),{surface},.T.)")

    faces = sequence(face(*part) for part in patches(body))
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
