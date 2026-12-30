"""Diagnostic choice of simple knots from the finish footprint only.

The engine transfers trace stations to the next parent. Restricting the
graded interval to the first actual field span prevents moving any prior
station, including those from supports. This control uses neither a stress
field nor Cartesian coordinates to choose the lines.
"""

from fractions import Fraction


def fraction(t):
    v = Fraction(t).limit_denominator(1_000_000)
    if abs(float(v) - t) > 1.0e-12:
        raise ValueError("unresolved field station")
    return v


def candidates(body, baseline, depth, contacts):
    ids = {p["id"]: i for i, p in enumerate(body["parents"])}
    marked = set()
    for r in body["boundary_regions"]:
        if r.get("lineage", {}).get("role") != "edge_finish":
            continue
        side = r["region"]
        i = ids[side["parent"]]
        a = side["axis"]
        marked.add((i, a, Fraction(side["upper"])))
        if contacts:
            other = [d for d in range(3) if d != a]
            for j, bounds in zip(other, side["domain"], strict=True):
                for pair in bounds:
                    knot = Fraction(*pair)
                    if 0 < knot < 1:
                        marked.add((i, j, knot))
    new = set()
    for i, axis, start in marked:
        unique = sorted(set(map(fraction, baseline["knots"][i][axis])))
        if start not in unique:
            raise ValueError("the boundary limit is not a field station")
        at = unique.index(start)
        for neighbor in (at - 1, at + 1):
            if 0 <= neighbor < len(unique):
                for level in range(1, depth + 1):
                    t = start + (unique[neighbor] - start) / (2**level)
                    new.add((i, axis, t.numerator, t.denominator))
    if not new:
        raise ValueError("no named finish footprint")
    return sorted(new)


def check_direct_knots(body, baseline, data, depth, contacts):
    """Compare direct marks with the independently constructed meridian test."""
    lookup = {p["id"]: i for i, p in enumerate(body["parents"])}
    owners = {
        lookup[r["region"]["parent"]]
        for r in body["boundary_regions"]
        if r.get("lineage", {}).get("role") == "edge_finish"
    }
    direct = candidates(body, baseline, depth, contacts)
    marked = sorted(tuple(v) for v in data["insertions"] if v[0] in owners)
    if direct != marked:
        raise ValueError("boundary-only rule differs on the finish parents")
    return len(direct)
