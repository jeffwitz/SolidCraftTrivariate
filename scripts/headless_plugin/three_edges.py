#!/usr/bin/env python3
"""Exercise original three-rail identities in actual SolidCraft commands.

Usage: python3 scripts/headless_plugin/three_edges.py WORKSPACE
Prepare WORKSPACE using build.sh and empty_document.py.
"""

import math

import runop
from design_tree import call, edit, read
from individual_edges import (
    BOX,
    ROOT,
    HEIGHT,
    command,
    stock,
    check_body,
    inspect_plugin,
)


def pick(doc, edges, tag, names, radius, round_edge=True):
    def on(edge, name):
        x, y, z = edge["mid"]
        if name == "upright":
            return x == BOX[1][0] and y == 0 and 0 < z < HEIGHT
        if not math.isclose(z, HEIGHT):
            return False
        return (
            (y == 0 and 0 < x < BOX[1][0])
            if name == "front"
            else (x == BOX[1][0] and 0 < y < BOX[2][1])
        )

    selected = []
    for name in names:
        candidates = [e for e in edges if on(e, name)]
        assert candidates, (name, tag)
        rail = max(candidates, key=lambda e: e["length"])
        selected.append({"type": "edge", "body": runop.BODY, "index": rail["index"]})
    op = "fillet" if round_edge else "chamfer"
    args = {
        "selection": selected,
        "whole_cap_contour": False,
        "tangent_chain": True,
        "radius_mm" if round_edge else "distance_mm": radius,
    }
    out = ROOT / (tag + ".sc")
    code, _, rows, err = runop.run(
        str(doc),
        str(out),
        [
            runop.plugin(op, args),
            command("inspect.measure"),
            command("model.edges", body=runop.BODY),
        ],
        "pick",
    )
    if code:
        raise ValueError(f"{tag}: {err}")
    assert rows[-3]["result"]["body_status"] == "native"
    print(tag, rows[-2]["bodies"][0]["volume_mm3"])
    return out, rows[-1]["edges"], rows[-2]


def main():
    inspect_plugin()
    doc, _, edges = stock("angle", BOX, [])
    for seq in ("ufr", "fru", "fur", "urf", "ruf", "rfu"):
        d, e = doc, edges
        for i, k in enumerate(seq):
            name, r, f = {
                "u": ("upright", 1, True),
                "f": ("front", 0.5, True),
                "r": ("right", 0.75, False),
            }[k]
            d, e, v = pick(d, e, seq + str(i), [name], r, f)
        area = 1 - math.pi / 4
        # Integral of the product of the two end offsets.
        overlap = 0.5**2 * (0.75 * area - 0.5 * (5 / 6 - math.pi / 4))
        expected = (
            32 * 20 * HEIGHT
            - area * HEIGHT
            - 32 * area * 0.5**2
            - 20 * 0.75**2 / 2
            + overlap
        )
        check_body(v, expected, 1e-5)
    for f in (True, False):
        grouped, _, v = pick(
            doc, edges, "together" + str(f), ["upright", "front", "right"], 0.5, f
        )
        area = 1 - math.pi / 4 if f else 0.5
        sq = 5 / 3 - math.pi / 2 if f else 1 / 3
        check_body(
            v, 32 * 20 * HEIGHT - (32 + 20 + HEIGHT) * area * 0.5**2 + sq * 0.5**3, 1e-5
        )
        if f:
            resize_group(grouped)


def resize_group(doc):
    rows = read(doc)
    assert len(rows) == 4, rows
    _, _, first, second = rows
    dest = ROOT / "resized.sc"
    call(doc, "resize", [edit(first, radius_mm=0.75)], dest)
    after = read(dest)
    lengths = sorted(row["params"]["radius_mm"] for row in after[1:])
    assert lengths == [0.5, 0.5, 0.75], after
    assert first["target"] != second["target"], rows
    assert read(doc) == rows
    print("Three independent dimensions on reopen", lengths)


if __name__ == "__main__":
    main()
