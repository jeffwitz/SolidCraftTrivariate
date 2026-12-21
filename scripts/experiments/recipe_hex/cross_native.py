"""One native, wide-integer revision for the certified crossed-sketch class."""

from copy import deepcopy
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import numpy as np

from src.nurbs_body.compiled import assemble, extract
from src.exact.bernstein import Q
from crossing_readback import complete
from cross_archive import cells
from profiles import from_feature, require
from oracle import reference

CONTEXT = "solidcraft-trivariate;crossed-graph/J3-R;wide-clamped-C0;closed-k50"


def encode(x):
    return json.dumps(
        x, separators=(",", ":"), sort_keys=True, allow_nan=False, ensure_ascii=False
    ).encode()


def digest(x):
    return "sha256:" + sha256(encode(x)).hexdigest()


def source(base, tag):
    t, op, *detail = tag
    if t in ("base", "top"):
        f, role = ("start", "cap_start") if t == "base" else ("end", "cap_end")
    elif t in ("front", "back", "end", "round"):
        f = "outer/" + base["outer"]["id"]
        role = "cap_fillet" if t == "round" else "lateral"
    elif t == "through":
        f = "feature/" + base["operations"][0]["id"] + "/wall"
        role = "pocket_wall"
    else:
        require(t in ("lateral", "bevel", "floor"), "unknown boundary")
        f = "feature/" + op + ("/floor" if t == "floor" else "/wall")
        op += "-op"
        role = dict(lateral="pocket_wall", bevel="cap_chamfer", floor="pocket_floor")[t]
    line = dict(operation_id=op, role=role)
    if detail:
        line["sketch_entity_id"] = detail[0]
    meta = dict(support=t)
    if len(detail) == 3:
        meta["source_interval"] = detail[1:]
    return dict(feature=f, lineage=line, metadata=meta)


def definition(m):
    if not __debug__:
        raise RuntimeError("certificates require assertions")
    require(
        m["schema"] == "native_feature_v1" and re.fullmatch("[a-f0-9-]+", m["uuid"]),
        "native identity",
    )
    s = deepcopy(m["section"])
    require(
        set(s) == {"schema", "base", "replay", "caps", "treatments"}
        and s["schema"] == "section_history_v1"
        and s["caps"] == s["treatments"] == [],
        "extra treatments",
    )
    s["replay"] = None
    b = s["base"]
    require(
        set(b) == {"family", "outer", "base_operation_id", "operations", "height_mm"}
        and b["family"] == "sketch_layers_v2",
        "unexpected sweep",
    )
    (through,) = b["operations"]
    require(
        set(through)
        == {"operation", "operation_id", "z_interval_mm", "id", "nurbs_entities"},
        "unexpected through cut",
    )
    cut, fillet, bevel = deepcopy(m["edits"])
    for i, e in enumerate((cut, fillet, bevel)):
        for k in ("changed", "deleted", "partition_change", "engine"):
            e.pop(k, None)
        require(
            set(e)
            == (
                {"kind", "request"}
                if not i
                else {"kind", "cap", "wall_feature", "operation"}
            ),
            "unknown edit",
        )
    req = cut["request"]
    require(
        set(req)
        == {
            "depth",
            "direction",
            "entry_face_identity",
            "frame",
            "host_entry_face",
            "profile",
            "sketch_feature",
        }
        and set(req["frame"]) == {"normal", "x_axis", "y_axis", "origin"},
        "unexpected cut fields",
    )
    require(
        set(fillet["operation"]) == {"kind", "radius_mm"}
        and set(bevel["operation"])
        == {"kind", "setback_first_mm", "setback_second_mm"},
        "unknown treatment field",
    )
    for i, loop in enumerate((b["outer"], through, req["profile"])):
        require(i == 1 or set(loop) == {"id", "nurbs_entities"}, "unexpected contour")
        for edge in loop["nurbs_entities"]:
            require(
                set(edge) == {"id", "degree", "knots", "controls"}
                and (i or edge["knots"] == [0, 0, 1, 1]),
                "unsupported knots",
            )
            require(
                all(
                    all(type(x) is int for x in p) and p[-1] > 0
                    for p in edge["controls"]
                ),
                "invalid controls",
            )
    x = dict(section=s, schema=m["schema"], uuid=m["uuid"], edits=[cut, fillet, bevel])
    # Read decimal millimetres on the input lattice, not the binary64 ulp.
    raw_height = b["height_mm"]
    require(
        type(raw_height) in (float, int)
        and through["z_interval_mm"] == [0, raw_height],
        "through extent",
    )
    b["height_mm"] = through["z_interval_mm"][1] = Q(str(raw_height))
    stock = from_feature(x)
    b["height_mm"] = through["z_interval_mm"][1] = raw_height
    for _, _, row in design(x):
        require(
            all(q > 0 and (q * 1000000).denominator == 1 for q in row.values()),
            "positive lengths on the input lattice",
        )
    names = [
        b["base_operation_id"],
        through["operation_id"],
        req["profile"]["id"] + "-op",
    ]
    require(len(set(names)) == 3, "duplicate operations")
    for loop in (b["outer"], through, req["profile"]):
        names.extend([loop["id"], *(e["id"] for e in loop["nurbs_entities"])])
    require(
        all(re.fullmatch(r"[a-zA-Z0-9._:#/+-]+", name) for name in names),
        "unsupported design name",
    )
    require(
        len(set(stock.lineage[1])) == 4
        and len(set([b["outer"]["id"], through["id"], req["profile"]["id"]])) == 3,
        "ambiguous source",
    )
    return x, stock


def design(m):
    cut, fillet, bevel = m["edits"]
    b = m["section"]["base"]
    d = bevel["operation"]
    r = cut["request"]
    return [
        ("tree-height", b["outer"]["id"], dict(height_mm=Q(str(b["height_mm"])))),
        (
            "tree-cut",
            r["profile"]["id"],
            dict(depth_mm=Q(r["depth"]["numerator"]) / Q(r["depth"]["denominator"])),
        ),
        (
            "tree-fillet",
            fillet["wall_feature"] + " +",
            dict(radius_mm=Q(*fillet["operation"]["radius_mm"])),
        ),
        (
            "tree-chamfer",
            bevel["wall_feature"] + " +",
            dict(
                distance_mm=Q(*d["setback_first_mm"]),
                second_mm=Q(*d["setback_second_mm"]),
            ),
        ),
    ]


def revise(m, changes):
    """One atomic multi-row edit. The base through interval follows the end cap."""
    x, _ = definition(m)
    cut, fillet, bevel = x["edits"]
    b = x["section"]["base"]
    dims = {k: v for _, _, row in design(x) for k, v in row.items()}
    require(changes.keys() <= dims.keys(), "unknown dimension")
    for k, v in changes.items():
        require(type(v) is int and v > 0, "positive integer nanometres required")
        dims[k] = Q(v, 1000000)
    h = dims["height_mm"]
    require(Q(str(float(h))) == h, "height storage")
    b["height_mm"] = b["operations"][0]["z_interval_mm"][1] = float(h)
    q = dims["depth_mm"]
    cut["request"]["depth"] = dict(
        numerator=str(q.numerator), denominator=str(q.denominator)
    )

    def length(k):
        n = dims[k] * 1000000
        require(n > 0 and n.denominator == 1, "off quantum")
        return [int(n), 1000000]

    fillet["operation"]["radius_mm"] = length("radius_mm")
    for field in ("distance_mm", "second_mm"):
        key = "setback_first_mm" if field == "distance_mm" else "setback_second_mm"
        bevel["operation"][key] = length(field)
    return x


def geometry(stock):
    ref = reference(stock)
    x0, x1, y0, y1, _ = map(float, stock.bounds)
    r = float(stock.radius)
    area = (x1 - x0 - 2 * r) * (y1 - y0 - 2 * r) - ref["through_area"]
    require(isfinite(area) and area > 0, "nonpositive top area")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "proof.gz"
        audit = complete(stock, True, path, False)
        for key, target in [("volume", "after"), ("floor_area", "floor")]:
            require(abs(audit[key] / ref[target] - 1) < 1e-4, "sketch veto: " + key)
        blocks = []
        owners = {}
        for i, (block, row) in enumerate(cells(path, audit["sha256"])):
            blocks.append(block)
            for a, h, *tag in row["boundary"]:
                owners[i, a, h] = tag
    audit.update(sketch=ref, top_area=area)
    return blocks, owners, audit


def compile_native(m, *, replay=False):
    """Replay builds a proof witness only. Extract *stored* lattices in all consumers."""
    x, stock = definition(m)
    blocks, owners, audit = geometry(stock)
    base = x["section"]["base"]
    body, order = assemble(
        blocks,
        lambda c: c.key[0],
        lambda c: "cross/" + "/".join(map(str, c.key)),
        lambda i, a, h: source(base, owners[i, a, h]),
    )
    for edit in x["edits"]:
        edit.update(
            engine=dict(kind="native_topology_edit"),
            partition_change="repartitioned",
            changed=[p["id"] for p in body["parents"]],
            deleted=[],
        )
    x.update(body=body, body_digest=digest(body), context=CONTEXT)
    if replay:
        require(
            x == m
            and digest(m["body"]) == x["body_digest"]
            and encode({k: v for k, v in x.items() if k != "body"})
            == encode({k: v for k, v in m.items() if k != "body"}),
            "revision does not reproduce the certified body",
        )
        x = m
    nets = extract(x["body"], order)
    require(len(nets) == len(blocks), "span count")
    for c, net in zip(blocks, nets, strict=True):
        require(
            np.array_equal(c.net, net),
            "parent extraction does not match certified coefficients",
        )
        c.net = net
    audit.update(
        body_digest=x["body_digest"],
        parents=len(body["parents"]),
        parent_interfaces=len(body["interfaces"]),
        source=CONTEXT,
    )
    return x, blocks, audit
