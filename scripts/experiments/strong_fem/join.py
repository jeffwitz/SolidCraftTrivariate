"""Join the two prism sets on their original oriented source intervals."""

from fractions import Fraction as F
import json
import sys
from copy import deepcopy
from pathlib import Path
from parts import part


def frac(t):
    return [t.numerator, t.denominator]


def src(w):
    s = w["metadata"]["source_domain"]
    return [F(**v) for v in s["oriented_subinterval"]]


def sub(w, x, y):
    r = deepcopy(w["region"])
    left, h = src(w)
    a, b = [F(*q) for q in r["domain"][0]]
    r["domain"][0] = [
        frac(t) for t in sorted(a + (b - a) * (q - left) / (h - left) for q in (x, y))
    ]
    return r, left > h


def build(k):
    d = part(k)
    shell = json.load(open(k + ".0.body.json"))
    if "h" not in d:
        return shell
    core = json.load(open(k + ".1.body.json"))
    H = d["H"]
    limit = frac(F(H, H + d["h"]))
    rings = []
    arcs = []
    for group, height, prefix in [(shell, H, "base"), (core, H + d["h"], "post")]:
        assert not group["embedded_edges"]
        for p in group["parents"]:
            p["id"] = prefix + p["id"]
            for h in p["controls"]:
                assert h[2] in (0, h[3])
                h[2] *= height
        for j in group["interfaces"]:
            for side in ["first", "second"]:
                j[side]["parent"] = prefix + j[side]["parent"]
        keep = []
        for w in group["boundary_regions"]:
            r = w["region"]
            r["parent"] = prefix + r["parent"]
            if r["axis"] == 2:
                w["feature"] = "bottom" if not r["upper"] else prefix + "-top"
            elif group is shell and w["lineage"]["role"] == "through_wall":
                rings.append(w)
                continue
            elif group is core:
                arcs.append(deepcopy(w))
                r["domain"][1][0] = limit
                w["feature"] = "post-side"
            keep.append(w)
        group["boundary_regions"] = keep
    shell["parents"] += core["parents"]
    shell["boundary_regions"] += core["boundary_regions"]
    shell["interfaces"] += core["interfaces"]
    # The annulus recipe appends the same arc array after the outer loop.
    recipes = json.load(open(k + ".cells.json"))
    outer_count = len(recipes[0]["spans"]) - len(recipes[1]["spans"])
    assert recipes[0]["spans"][outer_count:] == recipes[1]["spans"]

    def index(w):
        return int(w["lineage"]["sketch_entity_id"][1:])

    for w in rings:
        for q in arcs:
            if index(w) - outer_count != index(q):
                continue
            x = max(min(src(w)), min(src(q)))
            y = min(max(src(w)), max(src(q)))
            if x >= y:
                continue
            a, fa = sub(w, x, y)
            b, fb = sub(q, x, y)
            b["domain"][1][1] = limit
            shell["interfaces"].append(
                dict(
                    first=a,
                    second=b,
                    orientation=dict(
                        swap=False, flip_first=fa != fb, flip_second=False
                    ),
                )
            )
    return shell


for k in sys.argv[1:]:
    Path(k + ".native.json").write_text(json.dumps(build(k)))
