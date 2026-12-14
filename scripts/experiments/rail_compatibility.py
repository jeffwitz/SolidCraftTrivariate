"""Exact transverse rank check for a Q2 layer on complete Bezier spans."""

import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

t = sp.Symbol("t")


def bezier(values):
    n = len(values) - 1
    return sp.expand(
        sum(
            sp.binomial(n, i) * t**i * (1 - t) ** (n - i) * v
            for i, v in enumerate(values)
        )
    )


def span(parent, cell):
    windows = []
    for degree, knots, bounds in zip(
        parent["degrees"], parent["knots"], cell["domain"], strict=True
    ):
        seq = [sp.Rational(*pair) for pair in knots]
        match = [
            i
            for i in range(degree, len(seq) - degree - 1)
            if [float(seq[i]), float(seq[i + 1])] == bounds and seq[i] < seq[i + 1]
        ]
        if len(match) != 1 or any(
            seq.count(seq[j]) < degree for j in (match[0], match[0] + 1)
        ):
            raise ValueError("not a complete Bezier span")
        windows.append(slice(match[0] - degree, match[0] + 1))
    return np.asarray(parent["controls"], dtype=object).reshape(*parent["shape"], 4)[
        tuple(windows)
    ]


def rank_check(net, rail):
    (a, hi), (b, hj) = rail
    direction = 3 - a - b
    h = net.transpose(direction, a, b, 3)
    if hi:
        h = h[:, ::-1]
    if hj:
        h = h[:, :, ::-1]

    def curve(i, j):
        return sp.Matrix([bezier(v) for v in h[:, i, j].T])

    base = curve(0, 0)

    def derivative(d):
        return (d[:3, 0] * base[3] - base[:3, 0] * d[3]).applyfunc(sp.expand)

    u = derivative((h.shape[1] - 1) * (curve(1, 0) - base))
    v = derivative((h.shape[2] - 1) * (curve(0, 1) - base))
    if any(u.cross(v).applyfunc(sp.expand)):
        raise ValueError("transverse directions not collinear")
    if not any(derivative(base.diff(t)).cross(u).applyfunc(sp.expand)):
        raise ValueError("rank two not established")
    i = next(i for i in range(3) if u[i])
    if not v[i]:
        raise ValueError("zero transverse derivative")
    p, q = sp.fraction(sp.cancel(u[i] / v[i]))
    degree = int(max(sp.degree(p, t), sp.degree(q, t)))
    return dict(
        ratio=str(p / q), degree=degree, free_derivative_modes=max(0, 3 - degree)
    )


def inspect(parent, cell, rail):
    if cell.get("probe_weights") is not None:
        w = np.asarray(cell["probe_weights"]).reshape(3, 3, 3)
        if not np.all(np.diff(w, axis=3 - rail[0][0] - rail[1][0]) == 0):
            raise ValueError("field denominator varies along rail")
    return rank_check(span(parent, cell), rail)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("feature", type=Path)
    cli.add_argument("result", type=Path)
    args = cli.parse_args()
    parents = {
        p["id"]: p for p in json.loads(args.feature.read_text())["body"]["parents"]
    }
    rows = []
    for i, c in enumerate(json.loads(args.result.read_text())["sampled_cells"]):
        for rail in c["rails"]:
            try:
                result = inspect(parents[c["native_parent_id"]], c, rail)
            except ValueError as err:
                result = dict(refusal=str(err))
            rows.append(dict(cell=i, rail=rail, **result))
    print(json.dumps(rows))
