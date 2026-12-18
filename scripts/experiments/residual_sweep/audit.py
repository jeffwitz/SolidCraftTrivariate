"""Finite case audit of the two frozen sweeps, including an exact C1 subspace.

Uses the archived cutting frame (sweep x, height z, depth along -y).
All coordinate, normal, extraction and rank tests use fractions. Angles
only describe the input. Reject another frame or a different witness type.
"""

import collections
import csv
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys


def source_joins(work):
    doc = json.loads((work / "cross.json").read_text())
    request = doc["edits"][0]["request"]
    frame = request["frame"]
    for key, want in (
        ("x_axis", [1, 0, 0]),
        ("y_axis", [0, 0, 1]),
        ("normal", [0, -1, 0]),
    ):
        assert [
            F(int(c["numerator"]), int(c["denominator"])) for c in frame[key]
        ] == want

    def point(h):
        x, y, w = h
        return F(x, w), F(y, w)

    events = {}
    for axis, loop in enumerate(
        [doc["section"]["base"]["operations"][0], request["profile"]], 1
    ):
        spans = loop["nurbs_entities"]
        for prev, nxt in zip(spans[-1:] + spans, spans):
            a = prev["controls"]
            b = nxt["controls"]
            assert point(a[-1]) == point(b[0])
            x, y = point(a[-1])
            u, v = point(a[-2])
            s, t = point(b[1])
            det = (x - u) * (t - y) - (y - v) * (s - x)
            dot = (x - u) * (s - x) + (y - v) * (t - y)
            assert det and x not in events
            events[x] = (axis, y)
            print(
                "input",
                axis,
                x,
                y,
                "det",
                det,
                "angle",
                math.degrees(math.atan2(det, dot)),
            )
    return events


def weights(data):
    return {int(i): F(q) for i, q in (s.split(":") for s in data)}


def read(path):
    faces = collections.defaultdict(list)
    nodes, info, cells, points = {}, {}, {}, {}
    adj = collections.defaultdict(set)
    sources = []
    for line in path.read_text().splitlines():
        c, *data = line.split()
        if c == "S":
            sources.append(line)
        if c == "J":
            k, g, a, b, axis, o, left, right = map(int, data)
            faces[k].append((g, a, b, axis, o, left, right))
        if c == "E":
            e = int(data[0])
            info[e] = data[1:3]
            nodes[e] = []
        if c == "N":
            nodes[e].append((list(map(F, data[:4])), weights(data[4:])))
        if c == "V":
            i = int(data[0])
            cells[i] = []
        if c == "R":
            cells[i].append(weights(data))
        if c == "A":
            left, right = map(int, data[:2])
            adj[left].add(right)
            adj[right].add(left)
        if c == "C":
            points[int(data[0])] = tuple(map(F, data[1:]))
    for e, net in nodes.items():
        assert [r for h, r in net] == cells[e]
    return faces, nodes, info, (points, cells, adj), sources


def diff(a, b):
    return [x - y for x, y in zip(a, b)]


def cross(a, b):
    return [a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)]


def pt(p):
    return [v / p[3] for v in p[:3]]


def classify(a, b, axis, openings, events):
    """A single nonzero triple product witnesses distinct boundary planes."""
    if len(a) != 64 or len(b) != 64:
        return "prism", None
    assert axis == 0
    flags = set()
    oblique = False
    for i in (0, 3, 12, 15):
        p = pt(b[i])
        u = diff(p, pt(a[32 + i]))
        v = diff(pt(b[16 + i]), p)
        z = cross(u, v)
        if not any(z):
            continue
        oblique = True
        for dim, step in [(1, 1), (2, 4)]:
            side = i // (4 if dim == 1 else 1) % 4 // 3
            if any(row[2 * dim + side] != "0" for row in openings):
                continue
            w = diff(pt(b[i ^ step]), p)
            if not sum(t * h for t, h in zip(z, w)):
                continue
            coord = 3 - dim
            if p[0] not in events:
                flags.add("interior of arc")
            elif events[p[0]] == (coord, p[coord]):
                flags.add("source endpoint")
            else:
                flags.add("opposite wall")
    # Compare the complete homogeneous control layers, even if the
    # Cartesian test did not expose a disagreement at any corner.
    ratios = set()
    for i in range(16):
        assert a[48 + i] == b[i]
        for u, v in zip(diff(a[48 + i], a[32 + i]), diff(b[16 + i], b[i])):
            if u or v:
                ratios.add(u / v if v else None)
    if len(ratios) == 1 and None not in ratios and min(ratios) > 0:
        assert not oblique
        r = ratios.pop()
        return "proportional", r / (1 + r)
    assert oblique and len(flags) <= 1
    return next(iter(flags), "oblique"), None


def equations(left, right, t, cells):
    """Eliminate shared trace coefficients against both interior layers."""
    a, b = cells[left], cells[right]
    rows = []
    pivots = set()
    for i in range(16):
        assert a[48 + i] == b[i]
        row = b[i].copy()
        pivots.update(row)
        accumulate(row, a[32 + i], t - 1)
        accumulate(row, b[16 + i], -t)
        assert not sum(row.values())
        if row:
            rows.append(row)
    assert rows
    return left, right, t, pivots, rows


def accumulate(target, v, q):
    if not q:
        return
    for i, w in v.items():
        w = q * w + target.get(i, 0)
        if w:
            target[i] = w
        else:
            target.pop(i, None)


def eliminate(js, ids):
    """Exact sparse echelon reduction, preferring shared face pivots."""
    R = {}
    rest = []
    for f in ids:
        _, _, _, piv, rows = js[f]
        for row in rows:
            eq = row.copy()
            for p in list(eq.keys() & R.keys()):
                accumulate(eq, R[p], eq.pop(p))
            if not eq:
                continue
            x = (
                max(eq.keys() & piv, key=lambda i: (abs(eq[i]), -i))
                if eq.keys() & piv
                else max(eq, key=lambda i: (abs(eq[i]), -i))
            )
            if x not in piv:
                rest.append(x)
            val = -eq.pop(x)
            eq = {i: q / val for i, q in eq.items()}
            for p, w in R.items():
                if x in w:
                    accumulate(w, eq, w.pop(x))
            R[x] = eq
    assert all(sum(w.values()) == 1 for w in R.values())
    return R, rest


def degree(R, cells):
    """Compose on the right so that all prior column identities survive."""
    changed = {}
    negative = 0
    for e, rs in cells.items():
        if not any(w.keys() & R.keys() for w in rs):
            continue
        cp = []
        for w in rs:
            y = w.copy()
            for j in w.keys() & R.keys():
                accumulate(y, R[j], y.pop(j))
            negative += int(min(y.values()) < 0)
            assert sum(y.values()) == 1
            cp.append(y)
        changed[e] = cp
    return changed, negative


def local_rank(rows):
    piv = {}
    for w in rows:
        eq = w.copy()
        while eq:
            p = min(eq)
            t = eq.pop(p)
            if p not in piv:
                piv[p] = {j: -v / t for j, v in eq.items()}
                break
            accumulate(eq, piv[p], t)
    return len(piv)


def sweep_metric(path, accepted, js):
    """Tangential neighbours share a sweep length. Every cycle must close."""
    links = collections.defaultdict(list)
    extra = {js[k][:2]: js[k][2] for k in accepted}
    for line in path.read_text().splitlines():
        if not line.startswith("A "):
            continue
        _, left, right, d, order, t = line.split()
        i, j = int(left), int(right)
        if int(d) == 0:
            if not int(order) and (i, j) not in extra:
                continue
            fraction = extra.get((i, j), F(t))
            ratio = (1 - fraction) / fraction
        else:
            ratio = F(1)
        assert ratio > 0
        links[i].append((j, ratio))
        links[j].append((i, 1 / ratio))
    lengths = {}
    for root in links:
        if root in lengths:
            continue
        lengths[root] = F(1)
        todo = [root]
        while todo:
            i = todo.pop()
            for j, r in links[i]:
                known = lengths[i] * r
                if j not in lengths:
                    lengths[j] = known
                    todo.append(j)
                assert lengths[j] == known


def checks(db, keys, js):
    points, cells, adj = db
    R, _ = eliminate(js, keys)
    changed, negative = degree(R, cells)
    assert negative == 0
    assert all(points[k][3] > 0 for k in points)
    assert all(
        all(
            sum(points[j][c] * w for j, w in r.items()) == points[k][c]
            for c in range(4)
        )
        for k, r in R.items()
    )
    support = collections.defaultdict(set)
    over = []
    for e, rs in cells.items():
        cp = changed.get(e, rs)
        ids = set().union(*cp)
        if len(ids) != len(rs):
            over.append((e, len(ids) - len(rs)))
        for j in ids:
            support[j].add(e)
        if e in changed:
            assert local_rank(cp) == len(cp)
        for w in cp:
            assert min(w.values()) > 0 and sum(w.values()) == 1
    assert len(support) + len(R) == len(points)
    for sp in support.values():
        u = set(sp)
        todo = [u.pop()]
        while todo:
            new = u & adj[todo.pop()]
            u -= new
            todo.extend(new)
        assert not u
    assert max(map(len, support.values())) <= 64
    for key in keys:
        left, right, t, *_ = js[key]
        a, b = [changed.get(e, cells[e]) for e in (left, right)]
        for i in range(16):
            p = a[i + 48].copy()
            assert p == b[i]
            accumulate(p, a[i + 32], t - 1)
            accumulate(p, b[i + 16], -t)
            assert not p
    print(
        "faces",
        keys,
        "rank",
        len(R),
        "cells",
        len(changed),
        "over",
        over,
        "controls",
        len(support),
        "max",
        max(map(len, support.values())),
    )
    return not over


def group(js):
    # Preexisting shared coefficients, never spatial distance.
    remaining = set(js)
    while remaining:
        todo = [min(remaining)]
        remaining.remove(todo[0])
        group = []
        while todo:
            k = todo.pop()
            group.append(k)
            peers = [j for j in remaining if js[k][3] & js[j][3]]
            todo.extend(peers)
            remaining.difference_update(peers)
        yield sorted(group)


def drift(u, v):
    """Check all sixteen homogeneous differences at this planar station."""
    x = pt(v[0])[0]
    ratios = set()
    axes = set()
    for i in range(16):
        assert pt(v[i])[0] == x
        a, b = diff(u[i + 48], u[i + 32]), diff(v[i + 16], v[i])
        assert a[0] * b[0] > 0
        ratios.add(a[0] / b[0])
        axes.update(d for d in (1, 2, 3) if a[d] * b[0] != b[d] * a[0])
    assert len(ratios) == 1 and len(axes) == 1 and 3 not in axes
    return x, axes.pop()


def audit(work, name, events):
    faces, nodes, info, db, sources = read(work / (name + ".data"))
    js = {}
    orders = {}
    records = {}
    fragments = collections.Counter()
    labels = {}
    shifts = {}
    for k, data in faces.items():
        records[k] = [(g, a, b, d, left, right) for g, a, b, d, o, left, right in data]
        orders[k] = min(j[4] for j in data)
        if orders[k]:
            continue
        cases = set()
        for g, a, b, axis, o, left, right in data:
            if o:
                continue
            u, v = ([h for h, c in nodes[i]] for i in [left, right])
            category, t = classify(u, v, axis, [info[left][1], info[right][1]], events)
            fragments[category] += 1
            cases.add(category)
            if category == "oblique":
                witness = drift(u, v)
                assert shifts.setdefault(k, witness) == witness
            if t:
                assert len(data) == 1
                js[k] = equations(left, right, t, db[1])
        assert len(cases) == 1
        labels[k] = cases.pop()
    print(name, "working fragments", fragments)
    print("drift by station and axis", collections.Counter(shifts.values()))
    print(
        "original joins",
        collections.Counter(labels.values()),
        collections.Counter(orders.values()),
    )
    accepted = set()
    for keys in group(js):
        if checks(db, keys, js):
            accepted.update(keys)
    assert accepted and checks(db, sorted(accepted), js)
    sweep_metric(work / (name + ".data"), accepted, js)
    result = {k: (1 if k in accepted else o) for k, o in orders.items()}
    print("after", collections.Counter(result.values()))
    with (work / (name + ".csv")).open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "face",
                "axis",
                "left parent",
                "right parent",
                "fragments",
                "order",
                "diagnosis",
                "final order",
            ]
        )
        for k in sorted(records):
            (_, a, b, d, *_), *_ = records[k]
            writer.writerow(
                [k, d, a, b, len(records[k]), orders[k], labels.get(k, ""), result[k]]
            )
    details = next(
        row.split()
        for row in (work / (name + ".log")).read_text().splitlines()
        if row.startswith("layout ")
    )
    return (
        (sources, records, details[1], details[-1]),
        orders,
        result,
        F(details[5]),
        F(details[6]),
    )


def run(work):
    if not __debug__:
        raise RuntimeError("Run without -O. Exact checks use assertions.")
    events = source_joins(work)
    for old, new, count, total in [
        ("all", "retry", 90, 982),
        ("plain", "retryplain", 65, 414),
    ]:
        layout, base, exact, v0, pi0 = audit(work, old, events)
        assert len(base) == total and collections.Counter(base.values())[0] == count
        other, trial, final, v1, pi1 = audit(work, new, events)
        assert other == layout and pi0 == pi1
        for label, check in [
            ("extraction", exact),
            ("refit", trial),
            ("combined", final),
        ]:
            assert all(check[k] >= o for k, o in base.items())
            print(
                old, label, collections.Counter((o, check[k]) for k, o in base.items())
            )
        print("fitted volume change (mm^3)", float(v1 - v0))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
