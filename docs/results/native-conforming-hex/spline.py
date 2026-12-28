"""Independent exact face diagnostic for the frozen trivariate FE skeleton."""

import csv
from functools import cache
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from run import DEV, HERE
from screen import F, axes, closure, domain, map_to, sample, require

T = sp.Symbol("t")


@cache
def basis(p, knots):
    return sp.bspline_basis_set(p, tuple(map(sp.Rational, knots)), T)


def cubic(t):
    return [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3]


def stations(n):
    return [sp.Rational(2 * i + 1, 2 * n) for i in range(n)]


INVERSE = sp.Matrix([cubic(t) for t in stations(4)]).inv()


@cache
def transform(p, knots, span):
    require(1 <= p <= 3, "degree")
    lo, hi = sorted(span)
    require(lo < hi and all(not lo < k < hi for k in knots), "unrestricted knot")
    u, v = map(sp.Rational, span)
    values = sp.Matrix(
        [[f.subs(T, u + t * (v - u)) for f in basis(p, knots)] for t in stations(4)]
    )
    return INVERSE * values


@cache
def tensor(a, b):
    return sp.kronecker_product(a, b)


def net(q, r, rect):
    k = r["axis"]
    knots = [tuple(F(*x) for x in d) for d in q["knots"]]
    require(knots[k].count(F(int(r["upper"]))) == q["degrees"][k] + 1, "unclamped")
    ctrl = np.array(q["controls"], object).reshape(*q["shape"], 4)
    face = np.take(ctrl, -1 if r["upper"] else 0, axis=k).reshape(-1, 4)
    mats = [
        transform(q["degrees"][j], knots[j], span)
        for (_, j), span in zip(axes(r), rect)
    ]
    data = tensor(*(a.as_immutable() for a in mats)) * sp.Matrix(face.tolist())
    require(all(w > 0 for w in data[:, 3]), "nonpositive weights")
    return data


# Each cross product has degree at most six per variable. Seven distinct
# interior stations in each direction determine that polynomial exactly.
X = sp.Matrix([cubic(t) for t in stations(7)])


def integers(matrix):
    # A single positive scale cancels from each Cartesian quotient.
    den = sp.ilcm(*(x.q for x in matrix))
    return np.array([int(x * den) for x in matrix], dtype=object).reshape(matrix.shape)


CHECK = integers(sp.kronecker_product(X, X))


def same_points(a, b):
    x, y = CHECK @ integers(a), CHECK @ integers(b)
    return all(
        x[i, j] * y[i, 3] == y[i, j] * x[i, 3] for i in range(49) for j in range(3)
    )


def discrepancy(q, r, rect, data):
    u, v = 0.317, 0.693
    coords = [[float(a) + t * float(b - a)] for (a, b), t in zip(rect, (u, v))]
    coords.insert(r["axis"], [int(r["upper"])])
    oracle = sample(q, coords).reshape(3)
    h = np.kron(cubic(u), cubic(v)) @ np.asarray(data, float)
    return np.linalg.norm(oracle - h[:3] / h[3])


def rectangles(it, marks):
    a, b = it["first"], it["second"]
    ori = it["orientation"]
    require(not ori["swap"], "swap")
    pairs = []
    for axis, other, u, v, flip in zip(
        axes(a), axes(b), domain(a), domain(b), (ori["flip_first"], ori["flip_second"])
    ):
        x = [t for t in marks[axis] if u[0] <= t <= u[1]]
        y = [t for t in marks[other] if v[0] <= t <= v[1]]
        if flip:
            v = v[::-1]
            y = y[::-1]
        require(y == [map_to(t, u, v) for t in x] and len(x) > 1, "grid")
        pairs.append(list(zip(zip(x, x[1:]), zip(y, y[1:]))))
    for s, t in product(*pairs):
        yield (s[0], t[0]), (s[1], t[1])


def audit(body):
    parents = {p["id"]: p for p in body["parents"]}
    marks, _ = closure(body, parents)
    h = np.vstack([np.asarray(q["controls"], float) for q in parents.values()])
    scale = np.linalg.norm(np.ptp(h[:, :3] / h[:, 3, None], axis=0))
    total = aligned = interfaces = 0
    worst = 0.0
    for it in body["interfaces"]:
        ok = True
        for rects in rectangles(it, marks):
            nets = []
            for side, rect in zip(("first", "second"), rects):
                r = it[side]
                q = parents[r["parent"]]
                c = net(q, r, rect)
                worst = max(worst, discrepancy(q, r, rect, c) / scale)
                require(worst <= 1e-10, "parent disagreement")
                nets.append(c)
            a, b = nets
            require(same_points(a, b), "parametric mismatch")
            match = a * b[0, 3] == b * a[0, 3]
            ok &= match
            total += 1
            aligned += match
        interfaces += ok
    return [len(body["interfaces"]), interfaces, total, aligned, worst]


def main(stage, folder):
    require(stage in ("development", "reserved"), "stage")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "case",
            "interfaces",
            "direct",
            "rectangles",
            "matching",
            "relative_check",
            "failure",
        ]
    )
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        sha, file = line.split()
        name = file.removesuffix(".body.json")
        if (name in DEV) != (stage == "development"):
            continue
        data = (Path(folder) / file).read_bytes()
        require(hashlib.sha256(data).hexdigest() == sha, "input changed")
        try:
            writer.writerow([name, *audit(json.loads(data)), ""])
        except Exception as exc:
            writer.writerow([name, "", "", "", "", "", repr(exc)])
        sys.stdout.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])
