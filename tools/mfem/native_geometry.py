"""Write a native conforming NURBS multipatch with its original knot vectors."""

import math
from collections import defaultdict
from fractions import Fraction
from itertools import product
from export_mesh import SIDES, oriented_edges, propagate


def check_boundary(body, parents, exterior):
    """Cover every external patch face once by its native design regions."""
    rectangles = defaultdict(list)
    for record in body["boundary_regions"]:
        r = record["region"]
        key = (r["parent"], "uvw"[r["axis"]] + str(int(r["upper"])))
        rectangles[key].append(
            tuple(tuple(Fraction(*v) for v in interval) for interval in r["domain"])
        )
    if set(rectangles) != set(exterior):
        raise ValueError("native boundary and interface sides disagree")
    for (name, side), rects in rectangles.items():
        axis = "uvw".index(side[0])
        bounds = [
            (Fraction(*k[0]), Fraction(*k[-1]))
            for d, k in enumerate(parents[name]["knots"])
            if d != axis
        ]
        area = 0
        for i, rect in enumerate(rects):
            if len(rect) != 2 or not all(
                a <= lo < hi <= b for (lo, hi), (a, b) in zip(rect, bounds)
            ):
                raise ValueError("invalid native boundary interval")
            for other in rects[:i]:
                if all(max(a, c) < min(b, d) for (a, b), (c, d) in zip(rect, other)):
                    raise ValueError("overlapping native boundary regions")
            area += (rect[0][1] - rect[0][0]) * (rect[1][1] - rect[1][0])
        if area != (bounds[0][1] - bounds[0][0]) * (bounds[1][1] - bounds[1][0]):
            raise ValueError("incomplete native boundary coverage")


def ordered_parents(body, geometry_map):
    by_id = {p["id"]: p for p in body["parents"]}
    entries = sorted(geometry_map["parents"], key=lambda p: p["gismo_id"])
    names = [entry["native_parent_id"] for entry in entries]
    if (
        body["schema"] != "native_nurbs_body_v1"
        or not names
        or len(names) != len(set(names))
        or set(names) != set(by_id)
        or len(by_id) != len(body["parents"])
        or [e["gismo_id"] for e in entries] != list(range(len(names)))
    ):
        raise ValueError("invalid native parent-to-patch mapping")
    parents = {n: by_id[n] for n in names}
    for entry, p in zip(entries, parents.values()):
        if any(entry[key] != p[key] for key in ("degrees", "shape", "knots")):
            raise ValueError("geometry map differs from native parent")
        for d, n, raw in zip(p["degrees"], p["shape"], p["knots"], strict=True):
            knots = [Fraction(*k) for k in raw]
            if not (
                1 <= d < n
                and len(knots) == n + d + 1
                and knots == sorted(knots)
                and knots[0] < knots[-1]
                and knots.count(knots[0]) == knots.count(knots[-1]) == d + 1
            ):
                raise ValueError("invalid clamped knot vector")
        if len(p["shape"]) != 3 or math.prod(p["shape"]) != len(p["controls"]):
            raise ValueError("invalid native control lattice")
        if any(len(h) != 4 or h[3] <= 0 for h in p["controls"]):
            raise ValueError("expected positive homogeneous weights")
    return parents


def topology(body, parents):
    labels = {}
    links = defaultdict(list)
    for p in parents.values():
        for corner in product((0, 1), repeat=3):
            labels[p["id"], corner] = len(labels)
    classes = list(range(len(labels)))

    def root(i):
        while classes[i] != i:
            i = classes[i]
        return i

    def trace(side):
        p = parents[side["parent"]]
        if (
            type(side["axis"]) is not int
            or side["axis"] not in range(3)
            or type(side["upper"]) is not bool
        ):
            raise ValueError("invalid native interface side")
        axis = side["axis"]
        tangents = [i for i in range(3) if i != axis]
        knots = [[Fraction(*k) for k in ks] for ks in p["knots"]]
        if [[Fraction(*k) for k in d] for d in side["domain"]] != [
            [knots[t][0], knots[t][-1]] for t in tangents
        ]:
            raise ValueError("partial interface requires a conforming analysis view")
        return p, axis, tangents, knots

    def coord(side, tang):
        vals = list(tang)
        vals.insert(side["axis"], int(side["upper"]))
        return tuple(vals)

    def idx(p, side, ij):
        a, b = ij
        pos = [a, b]
        t = side["axis"]
        pos.insert(t, (p["shape"][t] - 1) * int(side["upper"]))
        i, j, k = pos
        return (i * p["shape"][1] + j) * p["shape"][2] + k

    for interface in body["interfaces"]:
        s, t = interface["first"], interface["second"]
        p, _, axes, ka = trace(s)
        q, _, bx, kb = trace(t)
        ori = interface["orientation"]
        flip = [ori["flip_first"], ori["flip_second"]]
        if ori["swap"]:
            bx.reverse()
        for ax, ay, reverse in zip(axes, bx, flip):
            v = kb[ay]
            if reverse:
                v = [v[-1] + v[0] - k for k in reversed(v)]
            if p["degrees"][ax] != q["degrees"][ay] or ka[ax] != v:
                raise ValueError("incompatible trace bases")
        sizes = [p["shape"][ax] for ax in axes]

        def orient(ij, shape):
            pair = [n - 1 - i if f else i for i, n, f in zip(ij, shape, flip)]
            return pair[::-1] if ori["swap"] else pair

        scale = None
        for ij in product(*map(range, sizes)):
            a = p["controls"][idx(p, s, ij)]
            b = q["controls"][idx(q, t, orient(ij, sizes))]
            ratio = Fraction(a[3], b[3])
            if any(x != ratio * y for x, y in zip(a, b)) or (
                scale is not None and ratio != scale
            ):
                raise ValueError("incompatible oriented homogeneous trace")
            scale = ratio
        links[p["id"]].append((q["id"], scale))
        links[q["id"]].append((p["id"], 1 / scale))
        for ij in product((0, 1), repeat=2):
            a = labels[p["id"], coord(s, ij)]
            b = labels[q["id"], coord(t, orient(ij, [2, 2]))]
            classes[root(b)] = root(a)
    scales, components = propagate(links, parents)
    corners = (
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    )
    vertices = {x: i for i, x in enumerate(sorted(set(map(root, classes))))}
    hexes = [[vertices[root(labels[n, c])] for c in corners] for n in parents]

    return scales, components, vertices, hexes


def build_mesh(body, geometry_map, resolved):
    parents = ordered_parents(body, geometry_map)
    names = list(parents)
    scales, components, vertices, hexes = topology(body, parents)
    clamped = {
        components[names[f["patch"]]]
        for f in resolved["supports"]
        if set(f["components"]) == {0, 1, 2}
    }
    if clamped != set(components.values()):
        raise ValueError(
            "each component requires a fully clamped face in polynomial Q2 mode"
        )

    def sides(r):
        return r["parent"], "uvw"[r["axis"]] + str(int(r["upper"]))

    interior = [sides(f[k]) for f in body["interfaces"] for k in ("first", "second")]
    if len(set(interior)) != len(interior):
        raise ValueError("duplicate interior side")
    patches = {n: i for i, n in enumerate(parents)}
    exterior = [(n, t) for n in parents for t in SIDES if (n, t) not in interior]
    check_boundary(body, parents, exterior)
    boundary = [
        (i + 1, 3, *(hexes[patches[n]][a] for a in SIDES[t]))
        for i, (n, t) in enumerate(exterior)
    ]
    lines = ["MFEM NURBS mesh v1.0", "dimension", "3"]
    for label, rows in [
        ("elements", [(1, 5, *h) for h in hexes]),
        ("boundary", boundary),
        ("edges", oriented_edges(hexes)),
    ]:
        lines += [label, str(len(rows)), *(" ".join(map(str, row)) for row in rows)]
    lines += ["vertices", str(len(vertices)), "patches"]
    for n, p in parents.items():
        lines += ["knotvectors", "3"]
        for d, shape, knots in zip(p["degrees"], p["shape"], p["knots"]):
            lines.append(
                " ".join(
                    map(
                        str,
                        [
                            d,
                            shape,
                            *[format(float(Fraction(*k)), ".17g") for k in knots],
                        ],
                    )
                )
            )
        lines += ["dimension", "3", "controlpoints_homogeneous"]
        a, b, c = p["shape"]
        for k, j, i in product(range(c), range(b), range(a)):
            h = p["controls"][(i * b + j) * c + k]
            lines.append(" ".join(format(float(scales[n] * x), ".17g") for x in h))
    return "\n".join(lines) + "\n", [
        dict(patch=patches[n], side=t, attribute=i + 1)
        for i, (n, t) in enumerate(exterior)
    ]
