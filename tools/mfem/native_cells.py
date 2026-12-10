"""Translate an exported single-span Q2 native analysis view to patch-local cells.

The geometry map supplies the actual XML patch ordinals for the resolved job.
All topology comes from declared native side interfaces.
"""

from fractions import Fraction


def as_manifest(body, geometry_map):
    if body["schema"] != "native_nurbs_body_v1":
        raise ValueError("expected native_nurbs_body_v1")
    parents = {p["id"]: p for p in body["parents"]}
    if len(parents) != len(body["parents"]):
        raise ValueError("duplicate parent")
    ordered = sorted(geometry_map["parents"], key=lambda p: p["gismo_id"])
    names = [p["native_parent_id"] for p in ordered]
    if (
        len(names) != len(parents)
        or set(names) != set(parents)
        or [p["gismo_id"] for p in ordered] != list(range(len(names)))
    ):
        raise ValueError("invalid native-to-analysis patch mapping")
    ids = {n: i for i, n in enumerate(names)}
    domains = {}
    for n in names:
        p = parents[n]
        if p["degrees"] != [2] * 3 or p["shape"] != [3] * 3 or len(p["controls"]) != 27:
            raise ValueError(
                "the temporary analysis view must supply one Q2 span per cell"
            )
        axes = [[Fraction(*k) for k in knots] for knots in p["knots"]]
        for k in axes:
            if (
                len(k) != 6
                or k[:3] != [k[0]] * 3
                or k[3:] != [k[-1]] * 3
                or k[0] >= k[-1]
            ):
                raise ValueError("expected a single clamped Q2 span")
        domains[n] = [(k[0], k[-1]) for k in axes]

    def side(r):
        axis, n = r["axis"], r["parent"]
        if (
            type(axis) is not int
            or axis not in range(3)
            or type(r["upper"]) is not bool
        ):
            raise ValueError("invalid native side")
        intervals = [tuple(Fraction(*v) for v in interval) for interval in r["domain"]]
        if intervals != [k for i, k in enumerate(domains[n]) if i != axis]:
            raise ValueError("partial native side needs a conforming analysis view")
        return {"patch": n, "side": "uvw"[axis] + str(int(r["upper"]))}

    parent = list(range(27 * len(names)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def ordinal(region, ab):
        coord = list(ab)
        coord.insert(region["axis"], 2 * region["upper"])
        return 9 * coord[0] + 3 * coord[1] + coord[2]

    faces = []
    for f in body["interfaces"]:
        a, b = f["first"], f["second"]
        orientation = f["orientation"]
        pairs = []
        for i in range(3):
            for j in range(3):
                uv = (
                    2 - i if orientation["flip_first"] else i,
                    2 - j if orientation["flip_second"] else j,
                )
                first, second = (
                    ordinal(a, (i, j)),
                    ordinal(b, uv[::-1] if orientation["swap"] else uv),
                )
                pairs.append((first, second))
                parent[find(27 * ids[b["parent"]] + second)] = find(
                    27 * ids[a["parent"]] + first
                )
        faces.append({"first": side(a), "second": side(b), "local_node_pairs": pairs})
    cells = [
        {
            "id": n,
            "degrees": [2] * 3,
            "controls_homogeneous": parents[n]["controls"],
            "scalar_dofs": [find(27 * ids[n] + i) for i in range(27)],
        }
        for n in names
    ]
    return {
        "cells": cells,
        "c0_faces": faces,
        "boundary_faces": [side(f["region"]) for f in body["boundary_regions"]],
    }
