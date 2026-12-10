"""Write a conforming rational Q2 analysis view as a native MFEM NURBS mesh."""

import argparse
import json
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path
from native_cells import trace_classes

# Local Bernstein control ordinals in source order (w fastest).
HEX = (0, 18, 24, 6, 2, 20, 26, 8)
SIDES = {
    "u0": (3, 0, 4, 7),
    "u1": (1, 2, 6, 5),
    "v0": (0, 1, 5, 4),
    "v1": (2, 3, 7, 6),
    "w0": (3, 2, 1, 0),
    "w1": (4, 5, 6, 7),
}
EDGES = (
    ((0, 1), (3, 2), (4, 5), (7, 6)),
    ((0, 3), (1, 2), (4, 7), (5, 6)),
    ((0, 4), (1, 5), (2, 6), (3, 7)),
)


def propagate(graph, nodes):
    """Solve value[b] = factor[a,b] * value[a] independently per component."""
    values, groups = {}, {}
    for start in nodes:
        if start in values:
            continue
        queue = deque([start])
        values[start] = Fraction(1)
        while queue:
            a = queue.popleft()
            groups[a] = start
            for b, ratio in graph[a]:
                expected = values[a] * ratio
                if b not in values:
                    values[b] = expected
                    queue.append(b)
                elif values[b] != expected:
                    raise ValueError(f"inconsistent multiplicative cycle at {a}, {b}")
    return values, groups


def patch_gauges(cells, interfaces):
    by_id = {c["id"]: c for c in cells}
    graph = defaultdict(list)
    for face in interfaces:
        a, b = [face[k]["patch"] for k in ("first", "second")]
        ratios = set()
        pairs = face["local_node_pairs"]
        if len(pairs) != 9:
            raise ValueError("a complete Q2 side needs nine paired controls")
        for col, key in enumerate(("first", "second")):
            side = face[key]["side"]
            if side not in SIDES:
                raise ValueError("invalid interface side")
            stride = (9, 3, 1)["uvw".index(side[0])]
            nodes = {i for i in range(27) if (i // stride) % 3 == int(side[1]) * 2}
            if nodes != {pair[col] for pair in pairs}:
                raise ValueError("paired controls must cover the declared Q2 side")
        for i, j in pairs:
            left = by_id[a]["controls_homogeneous"][i]
            right = by_id[b]["controls_homogeneous"][j]
            r = Fraction(left[3], right[3])
            if r <= 0 or any(x != r * y for x, y in zip(left, right)):
                raise ValueError("nonidentical physical interface control")
            if by_id[a]["scalar_dofs"][i] != by_id[b]["scalar_dofs"][j]:
                raise ValueError("unshared trace degree of freedom")
            ratios.add(r)
        if len(ratios) != 1:
            raise ValueError("incompatible rational trace gauges")
        ratio = ratios.pop()
        graph[a].append((b, ratio))
        graph[b].append((a, 1 / ratio))
    return propagate(graph, by_id)[0]


def oriented_edges(hexes):
    graph = defaultdict(list)
    for hexa in hexes:
        for direction in EDGES:
            group = []
            for i, j in direction:
                a, b = hexa[i], hexa[j]
                group.append((tuple(sorted((a, b))), 1 if a < b else -1))
            (a, sign), *others = group
            for b, other in others:
                graph[a].append((b, sign * other))
                graph[b].append((a, sign * other))
    signs, components = propagate(graph, sorted(graph))
    ids = {c: i for i, c in enumerate(sorted(set(components.values())))}
    return [
        (ids[components[e]], *(e if signs[e] == 1 else e[::-1])) for e in sorted(graph)
    ]


def export(manifest):
    cells = manifest["cells"]
    if not cells or any(
        c["degrees"] != [2] * 3
        or len(c["controls_homogeneous"]) != 27
        or len(c["scalar_dofs"]) != 27
        for c in cells
    ):
        raise ValueError("expected nonempty rational Q2 Bernstein cells")
    if len({c["id"] for c in cells}) != len(cells):
        raise ValueError("duplicate analysis cell id")
    if any(len(set(c["scalar_dofs"])) != 27 for c in cells):
        raise ValueError("collapsed degrees of freedom in a Q2 cell")
    gauges = patch_gauges(cells, manifest["c0_faces"])
    classes = trace_classes([c["id"] for c in cells], manifest["c0_faces"])
    # Disconnected, geometrically coincident controls must stay independent.
    roots = {}
    for c, labels in zip(cells, classes):
        for dof, label in zip(c["scalar_dofs"], labels):
            if roots.setdefault(dof, label) != label:
                raise ValueError(
                    "analysis DOF shared across disconnected native traces"
                )
    # Deduplicate only IDs from the certified trace topology.
    vertices = sorted({c["scalar_dofs"][i] for c in cells for i in HEX})
    vertex_ids = {dof: i for i, dof in enumerate(vertices)}
    ids = {c["id"]: i for i, c in enumerate(cells)}
    hexes = [[vertex_ids[c["scalar_dofs"][i]] for i in HEX] for c in cells]
    exterior = [(ids[f["patch"]], f["side"]) for f in manifest["boundary_faces"]]
    interior = [
        (ids[f[s]["patch"]], f[s]["side"])
        for f in manifest["c0_faces"]
        for s in ("first", "second")
    ]
    if sorted(exterior + interior) != sorted(
        (p, s) for p in range(len(cells)) for s in SIDES
    ):
        raise ValueError("incomplete or duplicated patch sides")
    boundary = [
        (i + 1, 3, *(hexes[p][j] for j in SIDES[s]))
        for i, (p, s) in enumerate(exterior)
    ]
    lines = ["MFEM NURBS mesh v1.0", "dimension", "3"]
    for title, rows in (
        ("elements", [(1, 5, *h) for h in hexes]),
        ("boundary", boundary),
        ("edges", oriented_edges(hexes)),
    ):
        lines.extend(
            [title, str(len(rows)), *(" ".join(map(str, row)) for row in rows)]
        )
    lines.extend(["vertices", str(len(vertices)), "patches"])
    shared = {}
    for c in cells:
        lines.extend(
            [
                "knotvectors",
                "3",
                *(["2 3 0 0 0 1 1 1"] * 3),
                "dimension",
                "3",
                "controlpoints_homogeneous",
            ]
        )
        for w in range(3):
            for v in range(3):
                for u in range(3):
                    i = 9 * u + 3 * v + w
                    h = tuple(x * gauges[c["id"]] for x in c["controls_homogeneous"][i])
                    if h[-1] <= 0 or shared.setdefault(c["scalar_dofs"][i], h) != h:
                        raise ValueError("incompatible global homogeneous control")
                    lines.append(" ".join(format(float(x), ".17g") for x in h))
    return "\n".join(lines) + "\n", [
        {"patch": p, "side": s, "attribute": i + 1} for i, (p, s) in enumerate(exterior)
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("boundary", type=Path)
    args = parser.parse_args()
    mesh, boundary = export(json.loads(args.manifest.read_text()))
    args.mesh.write_text(mesh)
    args.boundary.write_text(json.dumps(boundary, indent=2) + "\n")
