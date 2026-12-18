"""Finite review of the extraction, including the accepted joint substitutions."""

from collections import Counter
import csv
from fractions import Fraction as F
import json
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "residual_sweep"))
import audit


def verify_columns(path, cells, extra):
    # Compare one-sided normalized Bernstein differences in each active column.
    checked = Counter()
    for line in path.read_text().splitlines():
        if not line.startswith("A "):
            continue
        _, left, right, axis, order, t = line.split()
        left, right, axis, order = map(int, (left, right, axis, order))
        t = F(t)
        if (left, right, axis) in extra:
            t, order = extra[left, right, axis], 1
        a, b = cells[left], cells[right]
        if len(a) != 64 or len(b) != 64:
            assert not order
            continue
        d = (16, 4, 1)[axis]
        for i in range(64):
            if i // d % 4:
                continue
            A, B, P = [a[i + j * d] for j in (1, 2, 3)]
            Q, D, E = [b[i + j * d] for j in range(3)]
            assert P == Q
            if order:
                assert 0 < t < 1
                for k in set().union(A, B, P, D, E):
                    u, v, p, w, z = (s.get(k, 0) for s in (A, B, P, D, E))
                    assert (p - v) * (1 - t) == (w - p) * t
                    if order == 2:
                        assert (p - 2 * v + u) * (1 - t) ** 2 == (z - 2 * w + p) * t**2
        checked[order] += 1
    print("verified box fragments including closure", checked)


def source_slopes(work):
    doc = json.loads((work / "cross.json").read_text())
    slopes = {}
    for d, loop in enumerate(
        (
            doc["section"]["base"]["operations"][0],
            doc["edits"][0]["request"]["profile"],
        ),
        1,
    ):
        for span in loop["nurbs_entities"]:
            for i, j in [(0, 1), (-1, -2)]:
                x, y, w = span["controls"][i]
                u, v, z = span["controls"][j]
                side = int(F(u, z) > F(x, w))
                ends = slopes.setdefault(F(x, w), {})
                assert side not in ends
                ends[side] = F(y * z - v * w, x * z - u * w)
    return slopes


def corner_check(rows, events, slopes):
    found = {}
    for a, b in rows:
        for i in (0, 3, 12, 15):
            p = audit.pt(b[i])
            if p[0] not in events:
                continue
            d, target = events[p[0]]
            if p[d] != target:
                continue
            u, v = audit.pt(a[i + 32]), audit.pt(b[i + 16])
            pair = tuple((q[d] - p[d]) / (q[0] - p[0]) for q in (u, v))
            assert pair[0] != pair[1] and found.setdefault(p[0], pair) == pair
    assert found.keys() == events.keys()
    exact = sorted(float(x) for x in found if found[x] == (slopes[x][0], slopes[x][1]))
    print("exact one-sided slope pairs", exact)
    return len(exact) == len(events)


def choose(db, ids, groups):
    # Small components only in the frozen corpus. Try largest subsets first;
    # do not propagate a rejected pivot to a disjoint end of the component.
    for size in range(len(ids), 0, -1):
        for subset in combinations(ids, size):
            candidate, _ = audit.eliminate(groups, subset)
            changed, negative = audit.degree(candidate, db[1])
            if negative:
                print("rejected signed substitution", subset, negative)
                continue
            if any(len(set().union(*rs)) != len(rs) for rs in changed.values()):
                continue
            if audit.checks(db, subset, groups):
                return subset
    return ()


def check(work, name, events):
    path = work / (name + ".data")
    faces, nodes, info, db, sources = audit.read(path)
    pts, cells, adj = db
    groups, keys, orders, corners = {}, {}, {}, []
    for k, entries in faces.items():
        keys[k] = [(g, a, b, d, left, right) for g, a, b, d, o, left, right in entries]
        orders[k] = min(row[4] for row in entries)
        for g, a, b, d, o, left, right in entries:
            if o or d != 0:
                continue
            u, v = ([h for h, row in nodes[e]] for e in (left, right))
            if len(u) == len(v) == 64:
                corners.append((u, v))
            typ, t = audit.classify(u, v, d, [info[left][1], info[right][1]], events)
            if t:
                assert len(entries) == 1
                groups[k] = audit.equations(left, right, t, cells)
    tangent = corner_check(corners, events, source_slopes(work))
    picked = []
    for ids in audit.group(groups):
        picked.extend(choose(db, ids, groups))
    assert audit.checks(db, picked, groups)
    audit.sweep_metric(path, picked, groups)
    R, _ = audit.eliminate(groups, picked)
    changed, neg = audit.degree(R, cells)
    assert not neg
    cells.update(changed)
    for k in picked:
        orders[k] = 1
    extra = {(*groups[k][:2], 0): groups[k][2] for k in picked}
    verify_columns(path, cells, extra)
    details = next(
        line.split()
        for line in (work / (name + ".log")).read_text().splitlines()
        if line.startswith("layout ")
    )
    n = len(pts) - len(R)
    print(name, "orders", Counter(orders.values()), "controls", n)
    return (
        (sources, keys, details[1], details[-1], F(details[6])),
        orders,
        n,
        F(details[5]),
        tangent,
    )


def run(work, old, new):
    if not __debug__:
        raise RuntimeError("Assertions required")
    events = audit.source_joins(work)
    ref, base, n, v, _ = check(work, old, events)
    keys, trial, m, w, tangent = check(work, new, events)
    assert ref == keys and tangent
    print(
        "dV mm^3",
        float(w - v),
        "transitions",
        Counter((o, trial[k]) for k, o in base.items()),
    )
    with (work / (new + ".csv")).open("w") as stream:
        out = csv.writer(stream)
        out.writerow(("face", "axis", "first", "second", "old", "new"))
        for k in sorted(base):
            _, a, b, d, *_ = keys[1][k][0]
            out.writerow((k, d, a, b, base[k], trial[k]))
    assert all(trial[k] >= o for k, o in base.items()) and m <= n
    if old == "retry":
        assert Counter(trial.values())[0] < Counter(base.values())[0]


if __name__ == "__main__":
    run(Path(sys.argv[1]), *sys.argv[2:])
