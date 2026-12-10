"""Evaluate the homogeneous Jacobian and its two inward derivatives along the cap contact rail."""

import json
import sys
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
import sympy as s

x = s.symbols("t")
b = json.loads(Path(sys.argv[1]).read_bytes())["body"]
for region in b["boundary_regions"]:
    if region["lineage"]["role"] != "cap_fillet":
        continue
    r = region["region"]
    p = next(p for p in b["parents"] if p["id"] == r["parent"])
    a = r["axis"]
    t = 1 - a
    sign = 1 if r["upper"] else -1
    controls = np.array(p["controls"], dtype=object).reshape(*p["shape"], 4)
    assert (
        sorted(p["degrees"]) == [2, 3, 4]
        and p["degrees"][t] == 4
        and p["degrees"][a] == 2
    )
    assert (
        len(set(map(tuple, p["knots"][t]))) == 2
        and len(set(map(tuple, p["knots"][a]))) == 2
    )
    assert all(component[3] > 0 for component in p["controls"])
    assert p["knots"][2].count(p["knots"][2][-5]) == 3
    line = controls.transpose(t, a, 2, 3)[:, :, -4:, :]
    if not r["upper"]:
        line = line[:, ::-1, :, :]

    def jet(i, j):
        z = np.diff(np.diff(line, n=i, axis=1), n=j, axis=2)[:, -1, -1, :]
        scale = (
            s.factorial(2) / s.factorial(2 - i) * s.factorial(3) / s.factorial(3 - j)
        )
        return s.Matrix(
            [
                s.expand(
                    sum(
                        scale * int(row[k]) * comb(4, h) * x**h * (1 - x) ** (4 - h)
                        for h, row in enumerate(z)
                    )
                )
                for k in range(4)
            ]
        )

    H, A, Z = jet(0, 0), jet(1, 0), jet(0, 1)
    mat = s.Matrix.hstack(H.diff(x), A, Z, H)
    orient = sign * (1 if t == 0 else -1)

    def det(m):
        return s.factor(m.det(method="domain-ge"))

    assert det(mat) == 0
    print(p["id"], "rail", det(mat), flush=True)
    for name, col in [
        ("inward_wall", [A.diff(x), jet(2, 0), jet(1, 1), A]),
        ("inward_cap", [Z.diff(x), jet(1, 1), jet(0, 2), Z]),
    ]:
        der = 0
        for i in range(4):
            m = mat.copy()
            m[:, i] = col[i]
            der -= orient * det(m)
        f = s.Poly(der, x)
        n = f.degree()
        coeff = [
            sum(
                c * s.Rational(comb(i, j), comb(n, j))
                for (j,), c in f.terms()
                if j <= i
            )
            for i in range(n + 1)
        ]
        levels = [coeff]
        while len(levels[-1]) > 1:
            v = levels[-1]
            levels.append([(a + b) / 2 for a, b in zip(v, v[1:])])
        lower = min(min(row[0], row[-1]) for row in levels)
        assert lower > 0
        print(
            name,
            "certified Bernstein lower bound on both half intervals",
            lower,
            flush=True,
        )
