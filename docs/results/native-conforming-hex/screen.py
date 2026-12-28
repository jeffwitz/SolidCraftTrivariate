"""Offline tensor mesh diagnostic. Read only the parent volumes and their incidences."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import product
import math
import numpy as np
from scipy.interpolate import BSpline


class Groups:
    def __init__(self):
        self.parent = {}

    def root(self, a):
        r = self.parent.setdefault(a, a)
        if r != a:
            self.parent[a] = self.root(r)
        return self.parent[a]

    def join(self, a, b):
        a, b = self.root(a), self.root(b)
        if a != b:
            self.parent[max(a, b)] = min(a, b)


def require(condition, why):
    if not condition:
        raise ValueError(why)


def axes(r):
    return [(r["parent"], k) for k in range(3) if k != r["axis"]]


def domain(r):
    return [tuple(F(*x) for x in d) for d in r["domain"]]


def links(body):
    for it in body["interfaces"]:
        a, b = it["first"], it["second"]
        ori = it["orientation"]
        require(not ori["swap"], "swapped directions outside column screen")
        for d, flip in enumerate([ori["flip_first"], ori["flip_second"]]):
            u, v = domain(a)[d], domain(b)[d]
            yield axes(a)[d], u, axes(b)[d], v[::-1] if flip else v


def map_to(x, u, v):
    return v[0] + (x - u[0]) * (v[1] - v[0]) / (u[1] - u[0])


def count(parents, marks):
    return sum(math.prod(len(marks[p, k]) - 1 for k in range(3)) for p in parents)


def closure(body, parents):
    marks = {
        (p, k): {F(*x) for x in q["knots"][k]}
        for p, q in parents.items()
        for k in range(3)
    }
    native = count(parents, marks)
    for r in [x["region"] for x in body["boundary_regions"]]:
        for key, d in zip(axes(r), domain(r)):
            marks[key].update(d)
    wires = defaultdict(list)
    for a, u, b, v in links(body):
        marks[a].update(u)
        marks[b].update(v)
        wires[a].append((u, b, v))
        wires[b].append((v, a, u))
    work = [(a, x) for a, vec in marks.items() for x in vec]
    while work:
        a, x = work.pop()
        for u, b, v in wires[a]:
            if min(u) <= x <= max(u):
                y = map_to(x, u, v)
                if y not in marks[b]:
                    marks[b].add(y)
                    require(len(marks[b]) <= 512, "closure budget")
                    work.append((b, y))
    return {k: sorted(v) for k, v in marks.items()}, native


def split(vec, counts):
    return [
        x + (y - x) * j / n for x, y, n in zip(vec, vec[1:], counts) for j in range(n)
    ] + [vec[-1]]


def sample(q, vecs):
    ctrl = np.array(q["controls"], float).reshape(*q["shape"], 4)
    bases = []
    for k, v in enumerate(vecs):
        knots = [a / b for a, b in q["knots"][k]]
        basis = BSpline(
            knots, np.eye(q["shape"][k]), q["degrees"][k], extrapolate=False
        )
        bases.append(basis(np.asarray(v, float)))
    h = np.einsum("ia,jb,kc,abcd->ijkd", *bases, ctrl, optimize=True)
    require(np.all(h[..., 3] > 0), "invalid map weight")
    return h[..., :3] / h[..., 3, None]


def grid(body, parents, marks, h):
    # Equivalence is between individual knot intervals, not whole parent axes.
    g = Groups()
    for a, u, b, v in links(body):
        for i, (left, r) in enumerate(zip(marks[a], marks[a][1:])):
            if u[0] <= left and r <= u[1]:
                pair = sorted([map_to(x, u, v) for x in (left, r)])
                j = marks[b].index(pair[0])
                require(pair == marks[b][j : j + 2], "inconsistent interval")
                g.join((a, i), (b, j))
    sizes = Counter()
    for p, q in parents.items():
        vecs = [split(marks[p, k], [2] * (len(marks[p, k]) - 1)) for k in range(3)]
        xyz = sample(q, vecs)
        for k in range(3):
            edges = np.moveaxis(np.linalg.norm(np.diff(xyz, axis=k), axis=-1), k, 0)
            for i, (left, r) in enumerate(zip(edges[::2], edges[1::2])):
                key = g.root(((p, k), i))
                sizes[key] = max(sizes[key], 1, math.ceil((left + r).max() / h))
    result = {
        k: split(v, [sizes[g.root((k, i))] for i in range(len(v) - 1)])
        for k, v in marks.items()
    }
    require(
        max(map(len, result.values())) <= 512 and count(parents, result) <= 1_000_000,
        "mesh budget",
    )
    return result


def window(index, marks, r):
    a, b = axes(r)
    bounds = [
        (marks[key].index(left), marks[key].index(h))
        for key, (left, h) in zip([a, b], domain(r))
    ]
    idx = np.take(index[r["parent"]], -1 if r["upper"] else 0, axis=r["axis"])
    return idx[tuple(slice(2 * left, 2 * h + 1) for left, h in bounds)]


corners = np.array(
    [
        [0, 0, 0],
        [2, 0, 0],
        [2, 2, 0],
        [0, 2, 0],
        [0, 0, 2],
        [2, 0, 2],
        [2, 2, 2],
        [0, 2, 2],
    ]
)
edges = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
]
faces = [
    (0, 3, 2, 1),
    (4, 5, 6, 7),
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
]
order = np.vstack([corners, [(corners[i] + corners[j]) // 2 for i, j in edges]])


def mesh(body, parents, marks):
    # Index doubling lets both orders use one incidence graph. Only join
    # indices corresponding through a declared interface, never by position.
    index, all_xyz, n = {}, [], 0
    for p, q in parents.items():
        vecs = [split(marks[p, k], [2] * (len(marks[p, k]) - 1)) for k in range(3)]
        xyz = sample(q, vecs)
        all_xyz.append(xyz.reshape(-1, 3))
        m = all_xyz[-1].shape[0]
        index[p] = np.arange(n, n + m).reshape(xyz.shape[:3])
        n += m
    xyz = np.vstack(all_xyz)
    match = Groups()
    for it in body["interfaces"]:
        a, b = [window(index, marks, it[s]) for s in ("first", "second")]
        ori = it["orientation"]
        if ori["flip_first"]:
            b = b[::-1, :]
        if ori["flip_second"]:
            b = b[:, ::-1]
        require(a.shape == b.shape, "mismatched interface grid")
        for i, j in zip(a.flat, b.flat):
            match.join(int(i), int(j))
    ids = np.arange(n)
    for i in match.parent:
        ids[i] = match.root(i)
    residual = np.linalg.norm(xyz - xyz[ids], axis=1).max() / np.linalg.norm(
        np.ptp(xyz, axis=0)
    )
    require(residual <= 1e-10, f"oriented map mismatch {residual}")
    blocks = []
    for p, idx in index.items():
        start = np.indices(tuple((m - 1) // 2 for m in idx.shape)).reshape(3, -1).T * 2
        blocks.append(ids[idx[tuple((start[:, None, :] + order).transpose(2, 0, 1))]])
    cells = np.vstack(blocks)
    skin = {}
    for entry in body["boundary_regions"]:
        mat = ids[window(index, marks, entry["region"])]
        for i, j in product(range(0, len(mat) - 1, 2), range(0, mat.shape[1] - 1, 2)):
            face = tuple(sorted(mat[i : i + 3 : 2, j : j + 3 : 2].ravel()))
            require(face not in skin, "overlapping design regions")
            skin[face] = entry["feature"]
    return xyz, cells, skin, residual


def audit(cells, skin):
    owners = defaultdict(list)
    middle = {}
    graph = Groups()
    for e, element in enumerate(cells.tolist()):
        require(len(set(element)) == 20, "collapsed element")
        for (i, j), m in zip(edges, element[8:]):
            k = tuple(sorted((element[i], element[j])))
            require(middle.setdefault(k, m) == m, "midside mismatch")
        for k, f in enumerate(faces):
            cycle = [element[i] for i in f]
            owners[tuple(sorted(cycle))].append((e, k, cycle))
    boundary = Counter()
    groups = defaultdict(list)
    for key, owners_here in owners.items():
        e, k, c = owners_here[0]
        if key in skin:
            require(len(owners_here) == 1, "interior declared exterior")
            groups[skin[key]].append((e + 1, k + 1))
            boundary.update(zip(c, c[1:] + c[:1]))
        else:
            require(len(owners_here) == 2, "unpaired interior face")
            other, _, reverse = owners_here[1]
            i = reverse.index(c[0])
            require(c == [reverse[(i - j) % 4] for j in range(4)], "same direction")
            graph.join(e, other)
    require(skin.keys() <= owners.keys(), "uncovered design face")
    require(
        all(v == 1 and boundary[b, a] == 1 for (a, b), v in boundary.items()),
        "skin edge",
    )
    require(len({graph.root(i) for i in range(len(cells))}) == 1, "disconnected mesh")
    return groups, len(owners) - len(skin)


def deck(path, xyz, cells):
    used = np.unique(cells)
    ix = np.searchsorted(used, cells) + 1
    with path.open("w") as f:
        print("*NODE", file=f)
        for i, (x, y, z) in enumerate(xyz[used], 1):
            print(f"{i}, {x:.17g}, {y:.17g}, {z:.17g}", file=f)
        print(f"*ELEMENT, TYPE=C3D{cells.shape[1]}, ELSET=Solid", file=f)
        for i, row in enumerate(ix, 1):
            a = ", ".join(map(str, [i, *row[:15]]))
            if len(row) > 15:
                a += ",\n" + ", ".join(map(str, row[15:]))
            print(a, file=f)
    return len(used)
