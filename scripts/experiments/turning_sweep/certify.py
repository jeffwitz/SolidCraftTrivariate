"""Read back an end fan. Validate all source restrictions, including the exterior."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import re

from determinant import zeros, profile_error, restriction
from fan import audit, links, require
from fan import verify


def tolerance():
    text = (Path(__file__).resolve().parents[3] / "src/tolerance.rs").read_text()
    section = text.split("pub const APPROX:")[1].split("};")[0]
    return F(*(int(s) for s in re.findall(r": ([0-9_]+),", section)))


def cart(row):
    return [audit.pt(p) for p in row]


def lines(net):
    return [[net[i + 16 * k] for k in range(4)] for i in range(16)]


def rank_check(db):
    pts, cells, adj = db
    for e, rs in cells.items():
        require(audit.local_rank(rs) == len(rs), f"rank loss on {e}")
    require(audit.checks(db, [], {}), "support or column excess")


def incidence(before, after, old_ids):
    # Discover insertions by tracing paths, not from the generator's map.
    old = {(a, b, d): o for a, b, d, o, t in links(before)}
    actual = {(a, b, d): o for a, b, d, o, t in links(after)}
    require(len(actual) == len(list(links(after))), "repeated interfaces")
    new = {a: b for a, b, d in actual if d == 0 and a not in old_ids}
    fork = {a: n for a, n, d in actual if d == 0 and n not in old_ids}
    assert len(set(new.values())) == len(new) == len(fork) > 0
    assert set(new) == set(fork.values()) and set(new.values()) <= old_ids
    expected = {}
    split = {b: n for n, b in new.items()}
    for (a, b, d), o in old.items():
        if a in fork and d == 0:
            assert o == 0 and new[fork[a]] == b
            expected[a, fork[a], 0] = expected[fork[a], b, 0] = 1
        else:
            expected[a, b, d] = o
            if d and a in split:
                assert o > 0
                expected[split[a], split[b], d] = o
    assert expected == actual
    return fork, new, actual


def ledger(original, trial, fork, new, actual):
    def orders(fs):
        return {k: min(r[4] for r in rows) for k, rows in fs.items()}

    assert original.keys() == trial.keys()
    for k, rows in trial.items():
        seen = set()
        for g, a, b, d, o, left, r in rows:
            assert actual[left, r, d] == o
            if left in new:
                assert d and r in new
                assert any(
                    x[1:] == (a, b, d, o, new[left], new[r]) for x in original[k]
                )
                continue
            seen.add((g, a, b, d, left, new.get(r, r)))
        assert seen == {(g, a, b, d, left, r) for g, a, b, d, o, left, r in original[k]}
    base, now = orders(original), orders(trial)
    assert all(now[k] >= o for k, o in base.items())
    gains = [k for k in base if now[k] > base[k]]
    assert len(gains) == len(fork) and all(base[k] == 0 and now[k] == 1 for k in gains)
    print(
        "original orders",
        Counter(base.values()),
        "->",
        Counter(now.values()),
        "gains",
        sorted(gains),
    )


def surface(net, side, wall):
    # Constant-weight x,y along each wall fibre; height end planes and
    # strictly increasing z exclude a missing or overlapping wall strip.
    profiles = []
    for i in range(4):
        strip = cart(net[16 * i + side : 16 * i + 16 : 4])
        if wall:
            assert all(p[:2] == strip[0][:2] for p in strip)
        z = [p[2] for p in strip]
        assert z[0] < z[-1] and z == sorted(z)
        profiles.append(strip)
    return profiles


def exterior(old, region, side, kind):
    # Lexical face orientation: +/- depth is -/+ world y.
    prior = surface(old, side, kind == "wall")
    after = surface(region, side, kind == "wall")
    if kind == "wall":
        xs = [v[0][0] for v in after]
        ys = [v[0][1] for v in after]
        assert xs == sorted(xs) and xs[0] < xs[-1]
        assert ys == sorted(ys, reverse=(side == 0)) and ys[0] != ys[-1]
    elif all(row[1:] == prior[0][0][1:] for strip in prior for row in strip):
        raise ValueError("collapsed side")
    elif all(row[1] == prior[0][0][1] for strip in prior for row in strip):
        assert all(row[1] == prior[0][0][1] for strip in after for row in strip)
        assert all(len({p[0] for p in strip}) == 1 for strip in after)
    else:
        # Fillet: unchanged rational (y,z) fibre at every sweep index.
        assert all(
            [p[1:] for p in v] == [p[1:] for p in prior[0]] for v in after + prior
        )
    if kind == "wall" or all(
        row[1] == prior[0][0][1] for strip in prior for row in strip
    ):
        for i in (0, -1):
            assert all(v[i][2] == prior[0][i][2] for v in after + prior)


def caps(net, flags):
    for q, start in [(2, 0), (3, 12)]:
        if flags[q] == "0":
            strips = [cart(net[k + start : k + start + 4]) for k in range(0, 64, 16)]
            assert len({p[2] for row in strips for p in row}) == 1
            for row in strips:
                y = [p[1] for p in row]
                assert y == sorted(y, reverse=True) and y[0] > y[-1]


def check_pair(A, B, L, N, R, flags, h):
    assert zeros(B) == zeros(R)
    zl, zn = zeros(A), zeros(B)
    caps(L, flags[0])
    caps(N, flags[1])
    caps(R, flags[1])
    for a, b, left, n, r in zip(*map(lines, (A, B, L, N, R))):
        # Endpoint, untouched handles and the full exact tail restriction.
        assert left[0:2] == a[0:2] and left[-1] == a[-1] == n[0] == b[0]
        assert left[2][1:] == a[3][1:] and left[2][1] == a[2][1]
        assert n[1][1:] == b[0][1:] and n[2:] == restriction(b, h, False)[2:]
        assert r == restriction(b, h, True)
        for row in (left, n, r):
            assert len({p[3] for p in row}) == 1
            x = [p[0] for p in row]
            assert x[0] < x[3] and x == sorted(x)
    maxerr = F(0)
    walls = []
    for side, index in [(0, 4), (3, 5)]:
        if flags[0][index] == "0":
            exterior(A, L, side, "outer")
            exterior(B, N, side, "outer")
        elif flags[1][index] == "0":
            walls.append(side)
            exterior(B, N, side, "wall")
            for k in range(side, 16, 4):
                maxerr = max(maxerr, profile_error(cart(B[k::16]), cart(N[k::16]), h))
            # Order one toward the rail in sweep, two across it.
            for w in (-1, 0, 1):
                z = 1 if side else -1
                zl[1, w, z] = zn[-1, w, z] = ((0, 0, 2), (1, 0, 0))
    assert zeros(L) == zl and zeros(N) == zn
    return maxerr, walls


def geometry(before, after, fork, new, h):
    old, oinfo, odb = before
    trial, tinfo, db = after

    def data(nodes, e):
        return [tuple(p) for p, _ in nodes[e]]

    err = F(0)
    sides = Counter()
    for i, n in fork.items():
        j = new[n]
        assert oinfo[i] == tinfo[i] and oinfo[j] == tinfo[j] == tinfo[n]
        nets = [
            data(old, i),
            data(old, j),
            data(trial, i),
            data(trial, n),
            data(trial, j),
        ]
        error, walls = check_pair(*nets, [oinfo[i][1], oinfo[j][1]], h)
        sides.update(walls)
        err = max(err, error)
        for e, net in zip([i, n, j], nets[2:]):
            for row, p in zip(db[1][e], net, strict=True):
                assert all(
                    sum(db[0][a][k] * w for a, w in row.items()) == v
                    for k, v in enumerate(p)
                )
    assert sides[0] == sides[3] > 0
    # Everything else, including every triangular prism, is byte-equivalent
    # in sparse coefficients and point coordinates.
    assert db[1].keys() == odb[1].keys() | new.keys()
    for e in odb[1].keys() - fork.keys() - set(new.values()):
        assert db[1][e] == odb[1][e]
        assert all(db[0][k] == odb[0][k] for row in db[1][e] for k in row)
    # Triangle inequality: inherited Cartesian sqrt(2)*APPROX/2, plus err.
    limit = tolerance()
    print(
        "extra wall bound (mm)",
        float(err),
        "total (mm)",
        float(limit) * 2**-0.5 + float(err),
        "walls",
        sides,
    )
    require(limit > err and (limit - err) ** 2 >= limit**2 / 2, "composed wall bound")


def check(source, out, h):
    if not __debug__:
        raise RuntimeError("Assertions required")
    original, a, ia, odb, sources = audit.read(source)
    trial, b, ib, db, after = audit.read(out)
    assert sources == after
    fork, new, actual = incidence(source, out, odb[1].keys())
    ledger(original, trial, fork, new, actual)
    geometry((a, ia, odb), (b, ib, db), fork, new, h)
    rank_check(db)
    verify.verify_columns(out, db[1], {})
    audit.sweep_metric(out, [], {})
    print(
        "working elements",
        len(db[1]),
        "controls",
        len(db[0]),
        "all faces",
        Counter(actual.values()),
    )
