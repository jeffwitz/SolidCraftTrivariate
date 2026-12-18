"""Write and reread the accepted scalar net in the existing diagnostic dump syntax.

This is not a native document or a kernel interchange format. Run after verify.py.
"""

import csv
from pathlib import Path
import sys
import tempfile

import verify
from verify import audit


def substitution(source, faces, nodes, info, db, orders):
    groups = {}
    for key, entries in faces.items():
        previous = min(row[4] for row in entries)
        if orders[key] == previous:
            continue
        assert previous == 0 and orders[key] == 1
        ((_, _, _, axis, _, left, right),) = entries
        assert axis == 0
        a, b = ([h for h, row in nodes[e]] for e in (left, right))
        typ, t = audit.classify(a, b, axis, [info[left][1], info[right][1]], {})
        assert typ == "proportional"
        groups[key] = audit.equations(left, right, t, db[1])
    keys = sorted(groups)
    assert audit.checks(db, keys, groups)
    audit.sweep_metric(source, keys, groups)
    matrix, _ = audit.eliminate(groups, keys)
    changed, negative = audit.degree(matrix, db[1])
    assert not negative
    return matrix, changed, {(*row[:2], 0): row[2] for row in groups.values()}


def rewrite(source, out, ids, cells, extra):
    for line in source.read_text().splitlines():
        tag, *fields = line.split()
        if tag in ("E", "V"):
            element, row = int(fields[0]), 0
        elif tag in ("R", "N"):
            terms = [f"{ids[i]}:{w}" for i, w in sorted(cells[element][row].items())]
            row += 1
            fields = (fields[:4] if tag == "N" else []) + terms
        elif tag == "C":
            i = int(fields[0])
            if i not in ids:
                continue
            fields[0] = ids[i]
        elif tag == "A":
            key = tuple(map(int, fields[:3]))
            if key in extra:
                fields[3:] = [1, extra[key]]
        elif tag == "J":
            if tuple(map(int, (fields[6], fields[7], fields[4]))) in extra:
                fields[5] = 1
        else:
            print(line, file=out)
            continue
        print(tag, *fields, file=out)


def check_net(path, source_db, orders):
    faces, _, _, (pts, cells, _), _ = audit.read(path)
    assert {k: min(row[4] for row in entries) for k, entries in faces.items()} == orders
    assert set(pts) == set(range(len(pts)))
    original, old, _ = source_db
    assert cells.keys() == old.keys()
    for e, rows in cells.items():
        assert len(rows) == len(old[e]) == audit.local_rank(rows)
        for a, b in zip(old[e], rows):
            for k in range(4):
                assert sum(w * original[j][k] for j, w in a.items()) == sum(
                    w * pts[j][k] for j, w in b.items()
                )
    verify.verify_columns(path, cells, {})
    print("reread all elements", len(cells), "controls", len(pts))


def run(work, name):
    if not __debug__:
        raise RuntimeError("Assertions required")
    source = work / (name + ".data")
    with (work / (name + ".csv")).open() as stream:
        table = list(csv.DictReader(stream))
    assert all(int(r["old"]) <= int(r["new"]) for r in table)
    orders = {int(r["face"]): int(r["new"]) for r in table}
    faces, nodes, info, db, _ = audit.read(source)
    matrix, changed, extra = substitution(source, faces, nodes, info, db, orders)
    ids = {j: i for i, j in enumerate(sorted(db[0].keys() - matrix.keys()))}
    with tempfile.TemporaryDirectory(dir=work) as temp:
        candidate = Path(temp) / "candidate.data"
        with candidate.open("w") as stream:
            rewrite(source, stream, ids, db[1] | changed, extra)
        check_net(candidate, db, orders)
        candidate.replace(work / (name + ".final.data"))


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
