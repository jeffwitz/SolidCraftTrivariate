"""Finite trial on a materialized independent bridge. x/y/z frame of the archive."""

from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "independent_rails"))
import verify as verify
from verify import audit


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def links(path):
    for line in path.read_text().splitlines():
        if line.startswith("A "):
            _, i, j, d, o, t = line.split()
            yield int(i), int(j), int(d), int(o), F(t)


def section(edges):
    # Free leading section, followed by two disjoint walls. Find fork via
    # disappearance of a depth neighbour, never via an element number.
    sweep = {i: j for i, j, d, _, _ in edges if d == 0}
    leading = sweep.keys() - set(sweep.values())
    cross = [(i, j, d) for i, j, d, _, _ in edges if d]
    starts = [
        (i, j)
        for i, j, d in cross
        if i in leading
        and j in leading
        and d == 2
        and (sweep[i], sweep[j], d) not in cross
    ]
    require(starts, "no split at a leading section")
    front = set(sum(starts, ()))
    while True:
        nxt = front | {
            k for a, b, _ in cross if a in front or b in front for k in (a, b)
        }
        if nxt == front:
            break
        front = nxt
    require(front <= leading, "nonterminal component")
    pair = {i: sweep[i] for i in sorted(front)}
    require(
        len(pair) == len(set(pair.values())) and not front.intersection(pair.values()),
        "branching sweep",
    )
    for i, j, d, o, t in edges:
        if (
            i not in front
            and j not in front
            and i not in pair.values()
            and j not in pair.values()
        ):
            continue
        if d == 0:
            require(
                (i in front and not o) or (i in pair.values() and o <= 1),
                "incompatible sweep order",
            )
        else:
            require(
                o > 0
                and (
                    (i in front and j in front)
                    or (i in pair.values() and j in pair.values())
                ),
                "partial slice",
            )
    return pair, starts


def profile(pair, starts, edges):
    # Continuous signed transverse parameter across the uncut section.
    limits = {}
    for a, b in starts:
        t = next(t for i, j, d, o, t in edges if (i, j) == (a, b))
        limits[a] = (-t, F(0))
        limits[b] = (F(0), 1 - t)
    for _ in range(len(pair)):
        for i, j, d, _, t in edges:
            if i not in pair or not d:
                continue
            if i in limits:
                a, b = limits[i]
                want = (a, b) if d == 1 else (b, b + (b - a) * (1 - t) / t)
                require(limits.setdefault(j, want) == want, "non-tensor metric")
            if j in limits:
                a, b = limits[j]
                want = (a, b) if d == 1 else (a - (b - a) * t / (1 - t), a)
                require(limits.setdefault(i, want) == want, "non-tensor metric")
    radius = max(abs(x) for line in limits.values() for x in line)

    def square(a, b):
        return [
            v / radius**2
            for v in (a * a, (a * a + 2 * a * b) / 3, (b * b + 2 * a * b) / 3, b * b)
        ]

    return {i: square(*limits[i]) for i in pair}


def mix(a, b, t):
    return tuple(x + t * (y - x) for x, y in zip(a, b))


def split(p, h):
    first = [mix(a, b, h) for a, b in zip(p, p[1:])]
    left, right = [mix(a, b, h) for a, b in zip(first, first[1:])]
    return left, mix(left, right, h), right, first[-1]


def blend(a, b, t):
    result = {}
    audit.accumulate(result, a, 1 - t)
    audit.accumulate(result, b, t)
    return result


def shift(p, dx):
    return (p[0] + p[3] * dx, *p[1:])


def evaluate(row, points):
    return tuple(sum(t * points[j][k] for j, t in row.items()) for k in range(4))


def solve(equations, points):
    # Overdetermined exact solve: the boundary curves must be in the
    # proposed common trace space; never use a least squares projection.
    piv = {}
    for row, v in equations:
        a = row.copy()
        while a:
            i = min(a)
            c = a.pop(i)
            if i not in piv:
                piv[i] = ({j: t / c for j, t in a.items()}, tuple(x / c for x in v))
                break
            q, w = piv[i]
            audit.accumulate(a, q, -c)
            v = tuple(x - c * y for x, y in zip(v, w))
        else:
            require(not any(v), "incompatible transverse spaces")
    for i in sorted(piv, reverse=True):
        q, w = piv[i]
        points[i] = tuple(x - y for x, y in zip(w, evaluate(q, points)))


def design(source, h):
    faces, nodes, info, (pts, cells, adj), sources = audit.read(source)
    edges = list(links(source))
    pair, starts = section(edges)
    require(0 < h < 1, "invalid knot")
    speeds = profile(pair, starts, edges)
    new = {j: max(cells) + k + 1 for k, j in enumerate(pair.values())}
    copies = {}
    equations = []
    original = pts.copy()
    ratio = None
    for i, j in pair.items():
        require(
            i in nodes and j in nodes and len(nodes[i]) == len(nodes[j]) == 64,
            "need full cubic boxes",
        )
        left, old = cells[i], cells[j].copy()
        fan = cells[new[j]] = [None] * 64
        for k in range(16):
            p = [nodes[j][k + d][0] for d in (0, 16, 32, 48)]
            base = p[0]
            x = audit.pt(base)[0]
            run = (x - audit.pt(nodes[i][k + 32][0])[0]) / 2
            step = h * (audit.pt(p[1])[0] - x)
            require(run > 0 and step > 0, "nonpositive opening pace")
            t = run / (run + step)
            if ratio is None:
                ratio = t
            require(ratio == t, "inconsistent sweep metric")
            f = speeds[i][k % 4]
            inner, a, r = left[k + 32], old[k], old[k + 16]
            b = {
                copies.setdefault(m, max(original) + 1 + len(copies)): w
                for m, w in r.items()
            }
            # Keep two free layers on each side of both C1 seams. The
            # entering trace has the common topology; b can open the slit.
            left[k + 48] = fan[k] = blend(inner, a, t)
            fan[k + 16] = a
            fan[k + 32] = b
            fan[k + 48] = cells[j][k] = blend(b, r, h)
            cells[j][k + 32] = blend(old[k + 32], old[k + 48], h)
            q, _, next1, _ = split(p, h)
            equations.extend(
                (
                    (inner, shift(base, -run * f)),
                    (a, shift(base, step * f)),
                    (b, q),
                    (r, next1),
                )
            )
    solve(equations, pts)
    return pair, new, ratio, pts, cells


def connections(edges, pair, new, t, h):
    for i, j, d, o, r in edges:
        if d:
            yield i, j, d, o, r
            if i in new:
                yield new[i], new[j], d, o, r
        elif i in pair:
            yield i, new[j], 0, 1, t
            yield new[j], j, 0, 1, h
        elif i in new and o:
            yield i, j, d, o, r * (1 - h) / (1 - h * r)
        else:
            yield i, j, d, o, r


def emit(source, path, h):
    pair, new, t, pts, cells = design(source, h)
    lines = source.read_text().splitlines()

    def headers(tag):
        return [line.split() for line in lines if line.startswith(tag + " ")]

    junctions = headers("J")
    last = max(int(s[2]) for s in junctions)
    with path.open("w") as stream:

        def write(*args):
            print(*args, file=stream)

        for s in headers("S"):
            write(" ".join(s))
        for _, k, g, a, b, d, o, inner, r in junctions:
            i, j = int(inner), int(r)
            if int(d) and i in new:
                last += 1
                write("J", k, last, a, b, d, o, new[i], new[j])
            if not int(d) and i in pair:
                r, o = new[j], 1
            write("J", k, g, a, b, d, o, inner, r)
        for _, idx, kind, flags, *src in headers("E"):
            i = int(idx)
            for e in [new[i], i] if i in new else [i]:
                write("E", e, kind, flags, *src)
                for row in cells[e]:
                    write("N", *evaluate(row, pts), *terms(row))
        for e, rs in cells.items():
            write("V", e, len(rs))
            for row in rs:
                write("R", *terms(row))
        for i, p in sorted(pts.items()):
            write("C", i, *p)
        for row in connections(links(source), pair, new, t, h):
            write("A", *row)
    print(
        "inserted",
        len(new),
        "cubic elements, knot",
        h,
        "total controls",
        len(pts),
        flush=True,
    )


def terms(row):
    return [f"{k}:{v}" for k, v in sorted(row.items())]
