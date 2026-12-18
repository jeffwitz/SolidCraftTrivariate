"""Choose free physical control values by exact volume-increasing exchanges."""

from collections import defaultdict
from fractions import Fraction as F
import heapq
from kernel import add, apply


def basis(result, points):
    p = {
        i: {j: v * points[j][3] / points[i][3] for j, v in r.items()}
        for i, r in result.items()
    }
    print(
        "initial max coefficient",
        float(max(abs(v) for r in p.values() for v in r.values())),
    )
    changes = 0
    depend = defaultdict(set)
    candidates = []

    def remove(i):
        for j in p[i]:
            depend[j].remove(i)

    def record(i):
        for j, v in p[i].items():
            depend[j].add(i)
            if abs(v) > 1:
                heapq.heappush(candidates, (-abs(v), i, j))

    for i in p:
        record(i)
    while candidates:
        mag, i, j = heapq.heappop(candidates)
        if abs(p.get(i, {}).get(j, 0)) != -mag:
            continue
        remove(i)
        row = p.pop(i)
        x = row.pop(j)
        row[i] = F(-1)
        p[j] = {a: -v / x for a, v in row.items()}
        for k in sorted(depend[j]):
            remove(k)
            add(p[k], p[j], p[k].pop(j))
            record(k)
        record(j)
        changes += 1
    assert all(
        sum(r.values()) == 1 and max(map(abs, r.values())) <= 1 for r in p.values()
    )
    print(
        "basis exchanges",
        changes,
        "max row norm",
        float(max(sum(map(abs, r.values())) for r in p.values())),
    )
    return {
        i: {j: v * points[i][3] / points[j][3] for j, v in r.items()}
        for i, r in p.items()
    }


def report(cells, result):
    before = defaultdict(set)
    after = defaultdict(set)
    for e, rs in cells.items():
        for row in rs:
            for i in row:
                before[i].add(e)
            for i in apply(row, result):
                after[i].add(e)
    assert after.keys() == before.keys() - result.keys()
    print(
        "support",
        [
            (max(map(len, s.values())), sum(len(v) > 64 for v in s.values()))
            for s in (before, after)
        ],
    )


def store(path, pts, result):
    # Signed physical-control rows, not a geometry or job format.
    import csv

    with path.open("w") as stream:
        out = csv.writer(stream)
        out.writerow(("dependent", "free", "factor"))
        for i, row in sorted(result.items()):
            for j, v in sorted(row.items()):
                out.writerow((i, j, v * pts[j][3] / pts[i][3]))
