"""Construct an affine-complete constrained scalar field on the actual fitted net."""

from pathlib import Path
import sys
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "turning_sweep"))
from fan import audit, links, verify
from kernel import interface, insert, prolongation, apply, trace, integral


def read(path):
    faces, nodes, info, (pts, cells, adj), sources = audit.read(path)
    orders = {(i, j, d): o for i, j, d, o, t in links(path)}
    right = {j for i, j, d in orders if d == 0 and len(cells[j]) == 40}
    return pts, cells, orders, right


def build(path, folder):
    if not __debug__:
        raise RuntimeError("Assertions required")
    from oracle import check
    from walls import inventory
    from scan import scan
    from limit import equations
    from balance import basis, report, store

    verify_path = folder / "lift.csv"
    keys = {}
    for line in path.read_text().splitlines():
        if line.startswith("J "):
            k, g, a, b, d, o, i, j = map(int, line.split()[1:])
            keys[i, j, d] = k
    pts, cells, orders, right = read(path)
    verify.verify_columns(path, cells, {})
    print("contacts", Counter(orders.values()), "prism right", right)
    pivots = {}
    eqs = {}
    for key, o in orders.items():
        if o:
            continue
        rows = interface(cells, pts, key, right)
        eqs[key] = rows
        local = {}
        for r in rows:
            insert(r, local)
        before = len(pivots)
        for r in local.values():
            insert(r, pivots)
        print(
            "constraint",
            *key,
            len(rows),
            len(local),
            len(pivots) - before,
            "rank",
            len(pivots),
        )
    singular = scan(pts, cells)
    print("singular charts", len(singular))
    for key, rows in equations(cells, pts, singular):
        eqs[key] = rows
        before = len(pivots)
        for row in rows:
            insert(row, pivots)
        print("limit", key, len(rows), len(pivots) - before, "rank", len(pivots))
    result = prolongation(pivots)
    result = basis(result, pts)
    report(cells, result)
    print(
        "prolong",
        len(result),
        max(map(len, result.values())),
        sum(map(len, result.values())),
    )
    for i, r in result.items():
        for d in range(4):
            assert sum(v * pts[j][d] for j, v in r.items()) == pts[i][d]
    for k, rows in eqs.items():
        assert all(not apply(r, result) for r in rows)
    ranks = {}
    for (i, j, d), o in orders.items():
        if o:
            continue
        face = trace(cells[i], d, True, i in right)[0]
        rank = {}
        for r in face:
            insert(integral(apply(r, result)), rank)
        ranks[i, j, d] = len(rank)
        assert len(rank) > 4
    store(verify_path, pts, result)
    check(verify_path, pts, cells, orders, right)
    inventory(folder / "faces.csv", pts, cells, orders, right, keys, ranks)
    print("verified", len(pts) - len(result), Counter(ranks.values()))


if __name__ == "__main__":
    import tempfile
    import hashlib

    src, out = map(Path, sys.argv[1:])
    if out.exists():
        raise FileExistsError(out)
    hashes = {
        "471878964dd6644511375b975292d99d36575ad811e6ecb228c718941ae41f16",
        "a6ba7e8ac0ef319c8de5b46a81c031e8a361a042aaf167a30f9bc1a1cfa8ae00",
    }
    if hashlib.sha256(src.read_bytes()).hexdigest() not in hashes:
        raise ValueError("not the frozen export")
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        candidate = Path(tmp) / "verified"
        candidate.mkdir()
        build(src, candidate)
        candidate.rename(out)
