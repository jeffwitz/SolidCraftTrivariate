"""Cross-check every geometric candidate against literal native parent incidence."""

import sys
import json
from fractions import Fraction as F
import numpy as np
from trace import pairs, Edge


def iv(data):
    return tuple(F(*a) for a in data)


def audit(k):
    b = json.load(open(k + ".native.json"))
    groups = json.load(open(k + ".tiles.json"))
    checks = []
    for level in range(len(groups)):
        tiles = []
        for i, g in enumerate(groups):
            if i < level:
                continue
            for t in g:
                prefix = "" if len(groups) == 1 else ["base", "post"][i]
                tiles.append(dict(t, id=prefix + t["id"]))
        edges = []
        for z, t in enumerate(tiles):
            p, q, _ = t["d"]
            c = np.array(t["net"], dtype=object).reshape(p + 1, q + 1, 3)
            for a in (0, 1):
                for h in (0, 1):
                    e = Edge(c.take(-h, axis=a), [0, 1, 2], len(edges))
                    e.ident = (t["id"], a, bool(h))
                    e.tan = iv(t["domain"][1 - a])
                    e.fixed = iv(t["domain"][a])[h]
                    edges.append(e)

        def ref(s):
            return (s["parent"], s["axis"], s["upper"])

        def endpoint(e, r):
            left, h = e.tan
            return [left + x * (h - left) for x in r]

        matched = set()
        found = set()
        for a, c, ar, cr in pairs(edges):
            matched.update([a.index, c.index])
            A, C = endpoint(a, ar), endpoint(c, cr)
            if a.ident[0] == c.ident[0]:
                assert (
                    a.ident[1] == c.ident[1]
                    and a.ident[2] != c.ident[2]
                    and a.fixed == c.fixed
                    and A == C
                )
                continue
            assert a.fixed == int(a.ident[2]) and c.fixed == int(c.ident[2])
            for j, r in enumerate(b["interfaces"]):
                left, h = r["first"], r["second"]
                if ref(left) == c.ident:
                    left, h = h, left
                if (ref(left), ref(h)) != (a.ident, c.ident):
                    continue
                o = r["orientation"]
                assert not o["swap"] and not o["flip_second"]
                x, y = iv(left["domain"][0])
                u, v = iv(h["domain"][0])
                if o["flip_first"]:
                    u, v = v, u
                if (
                    min(A) >= x
                    and max(A) <= y
                    and [(t - x) * (v - u) / (y - x) + u for t in A] == C
                ):
                    found.add(j)
                    break
            else:
                raise ValueError((k, a.ident, c.ident, A, C))
        expected = {
            j
            for j, r in enumerate(b["interfaces"])
            if not level
            or all(r[s]["parent"].startswith("post") for s in ["first", "second"])
        }
        assert found == expected, (k, found ^ expected)
        for e in edges:
            if e.index in matched:
                continue
            regions = [
                iv(r["region"]["domain"][0])
                for r in b["boundary_regions"]
                if ref(r["region"]) == e.ident
                and (level or iv(r["region"]["domain"][1])[0] == 0)
            ]
            assert e.fixed == int(e.ident[2])
            assert (
                sum(
                    max(0, min(h, e.tan[1]) - max(left, e.tan[0]))
                    for left, h in regions
                )
                == e.tan[1] - e.tan[0]
            )
        checks.append(
            dict(group=level, interfaces=len(found), boundary=len(edges) - len(matched))
        )
    print(k, checks, flush=True)


for k in sys.argv[1:]:
    audit(k)
