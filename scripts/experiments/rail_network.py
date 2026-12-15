"""Exact geometric coefficients for the local rational layer experiment."""

import argparse, json
from pathlib import Path
import sympy as sp
from rail_compatibility import span, t, bezier


def jets(net, rail):
    (a, hi), (j, hj) = rail
    d = 3 - a - j
    h = net.transpose(d, a, j, 3)
    if hi:
        h = h[:, ::-1]
    if hj:
        h = h[:, :, ::-1]

    def curve(i, j):
        return sp.Matrix([bezier(v) for v in h[:, i, j].T])

    base = curve(0, 0)

    def der(x):
        return (x[:3, 0] * base[3] - base[:3, 0] * x[3]).applyfunc(sp.expand)

    u, v, w = (
        der((h.shape[1] - 1) * curve(1, 0)),
        der((h.shape[2] - 1) * curve(0, 1)),
        der(base.diff(t)),
    )
    if not any(u.cross(w).applyfunc(sp.expand)):
        raise ValueError("insufficient rank")
    sol = sp.linsolve((u.row_join(w), v))
    if not sol:
        raise ValueError("missing rail identity")
    r, q = next(iter(sol))
    p, q = sp.cancel(1 / r), sp.cancel(q)
    if (
        not p.is_polynomial(t)
        or not q.is_polynomial(t)
        or sp.degree(p, t) > 3
        or sp.degree(q, t) > 1
        or sp.Poly(p, t).count_roots(0, 1)
    ):
        raise ValueError("unsupported transverse coefficients")
    return p, q


def generate(body, solution, exact=None):
    parents = {p["id"]: p for p in body["parents"]}
    for i, c in enumerate(solution["sampled_cells"]):
        rails = c["rails"]
        if not rails or max(c["probe_weights"]) == 1:
            continue
        net = span(parents[c["native_parent_id"]], c)
        coeff = [jets(net, r) for r in rails]
        if exact is not None:
            for rail, (p, q) in zip(rails, coeff):
                (a, hi), (b, hb) = rail
                axis = 3 - a - b
                curve = net.transpose(axis, a, b, 3)[
                    :, -1 if hi else 0, -1 if hb else 0
                ]
                for end in (0, 1):
                    if any(r[0] == [axis, bool(end)] for r in rails):
                        continue
                    point = curve[-1 if end else 0]
                    adj = curve[-2 if end else 1]
                    velocity = tuple(
                        sp.Rational(
                            (1 - 2 * end)
                            * (len(curve) - 1)
                            * (x * point[3] - y * adj[3]),
                            point[3] ** 2,
                        )
                        for x, y in zip(adj[:3], point[:3])
                    )
                    exact[i, axis, end] = (
                        rail,
                        p.subs(t, end),
                        q.subs(t, end),
                        sp.diff(p, t).subs(t, end),
                        q,
                        velocity,
                    )
        if len(rails) == 2:
            for k, (p, q) in enumerate(coeff):
                (_, high), end = rails[1 - k]
                if (
                    end != rails[k][1]
                    or q.subs(t, int(high))
                    * (1 - 2 * high)
                    * coeff[1 - k][0].subs(t, int(rails[k][0][1]))
                    != 1
                ):
                    raise ValueError("corner incompatibility")
        yield (
            i,
            [
                float(poly.coeff(t, k))
                for pair in coeff
                for poly, n in zip(pair, [4, 2])
                for k in range(n)
            ],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("feature", type=Path)
    cli.add_argument("reference", type=Path)
    args = cli.parse_args()
    for i, data in generate(
        json.loads(args.feature.read_text())["body"],
        json.loads(args.reference.read_text()),
    ):
        print(i, *data)
