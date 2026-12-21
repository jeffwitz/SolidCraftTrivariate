"""Rebuild the crossed-sketch fitted hex partition from one audited feature."""

import json
from math import isfinite

from profiles import from_feature, require
from crossing_readback import complete
from cross_archive import cells
from oracle import reference
from space import Mesh


def recipe(feature):
    if not __debug__:
        raise ValueError("The fitted compiler requires Python assertions")
    section = feature["section"]
    require(not section["caps"] and not section["treatments"], "additional treatments")
    stock = from_feature(feature)
    for key, role in [("start", "cap_start"), ("end", "cap_end")]:
        regions = [
            b for b in feature["body"]["boundary_regions"] if b["feature"] == key
        ]
        expected = dict(operation_id=stock.lineage[0], role=role)
        require(
            regions and all(b["lineage"] == expected for b in regions),
            "cap lineage: " + key,
        )
    return stock


def rebuild(root, feature):
    from cross_native import CONTEXT, compile_native

    if feature.get("context") == CONTEXT:
        from src.nurbs_body.patch_step import step

        _, blocks, audit = compile_native(feature, replay=True)
        from hashlib import sha256

        preview = step(feature["body"]).encode()
        audit["step_sha256"] = sha256(preview).hexdigest()
        dest = root / "source.step"
        if dest.exists():
            require(dest.read_bytes() == preview, "changed native boundary")
        else:
            dest.write_bytes(preview)
        require(not (root / "hex.jsonl.gz").exists(), "second geometry in shared study")
        mesh = Mesh(blocks)
    else:
        if any(p["id"].startswith("cross/") for p in feature["body"]["parents"]):
            raise ValueError("unsupported native crossing context")
        stock = recipe(feature)
        x0, x1, y0, y1, _ = map(float, stock.bounds)
        r = float(stock.radius)
        ref = reference(stock)
        area = (x1 - x0 - 2 * r) * (y1 - y0 - 2 * r) - ref["through_area"]
        require(isfinite(area) and area > 0, "nonpositive top area")
        path = root / "hex.jsonl.gz"
        audit = complete(stock, True, path, False)
        for key, target in [("volume", "after"), ("floor_area", "floor")]:
            require(abs(audit[key] / ref[target] - 1) < 1e-4, "sketch veto: " + key)
        audit.update(sketch=ref, top_area=area, body_digest=feature["body_digest"])
        mesh = Mesh(block for block, _ in cells(path, audit["sha256"]))
    (root / "geometry.json").write_text(
        json.dumps(audit, indent=2, allow_nan=False) + "\n"
    )
    print(
        "Certified",
        audit["hexes"],
        "hexes;",
        audit["paired_faces"],
        "joins;",
        audit["sha256"],
        flush=True,
    )
    require(
        len(mesh.pairs) == audit["paired_faces"] and len(mesh.nets) == audit["hexes"],
        "incomplete extraction",
    )
    return mesh, audit
