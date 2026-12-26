"""Exact sign and vanishing locus on every closed Bezier span."""

from itertools import product
import sympy as sp, numpy as np, math, json
from functools import lru_cache

xyz = sp.symbols("u v t")


def indices(degrees):
    return product(*(range(d + 1) for d in degrees))


@lru_cache(None)
def sign(deg, ctrl):
    h = sp.zeros(1, 4)
    for ijk, p in zip(indices(deg), ctrl):
        basis = math.prod(
            math.comb(d, i) * x**i * (1 - x) ** (d - i)
            for d, i, x in zip(deg, ijk, xyz)
        )
        h += basis * sp.Matrix([p])
    assert all(pt[-1] > 0 for pt in ctrl)
    h = h.applyfunc(sp.expand)
    mat = sp.Matrix.vstack(*(h.diff(x) for x in xyz), h)
    det = sp.Poly(mat.det(method="berkowitz"), *xyz)
    deg = det.degree_list()
    coeff = {
        k: sum(
            c
            * math.prod(
                sp.Rational(math.comb(i, j), math.comb(d, j))
                for d, i, j in zip(deg, k, m)
            )
            for m, c in det.terms()
        )
        for k in indices(deg)
    }
    zeros = {k for k, c in coeff.items() if not c}
    low = min(c for c in coeff.values() if c)
    assert low > 0, (deg, low)
    if zeros:
        assert (
            deg[1] > 0
            and deg[2] > 0
            and zeros == {(i, deg[1], deg[2]) for i in range(deg[0] + 1)}
        ), zeros
    return dict(
        degree=list(map(int, deg)),
        minimum_positive=str(low),
        max_weight=max(pt[-1] for pt in ctrl),
        zero_rail=bool(zeros),
    )


results = {}
for stem in ["step", "pocket", "end", "boss"]:
    spans = []
    for p in json.load(open(stem + ".body.json"))["parents"]:
        deg = tuple(p["degrees"])
        net = np.array(p["controls"], object).reshape(*p["shape"], 4)
        for d, kn in zip(deg, p["knots"]):
            assert all(kn.count(t) == d + int(t in [kn[0], kn[-1]]) for t in kn)
        for ix in product(*(range(0, n - 1, d) for n, d in zip(p["shape"], deg))):
            ctrl = net[tuple(slice(i, i + d + 1) for i, d in zip(ix, deg))]
            cert = sign(deg, tuple(map(tuple, ctrl.reshape(-1, 4))))
            assert cert["zero_rail"] == (deg[1] == 2 and ix[1:] == (2, 1))
            spans.append(dict(parent=p["id"], start=ix, **cert))
    results[stem] = spans
    print(stem, len(spans), sum(r["zero_rail"] for r in spans), flush=True)
json.dump(results, open("jacobians.json", "w"), indent=2)
