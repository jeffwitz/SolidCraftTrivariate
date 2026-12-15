"""Recover the enriched displacement and stress from the test solve."""

import argparse, json, sys
from itertools import product
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial as Poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_analysis"))
from sample_nodal_fields import evaluate


def correction(cell, lift, x):
    (a, ha), (b, hb) = cell["rails"][0]
    order = [3 - a - b, a, b]
    sign = np.array([1, 1 - 2 * ha, 1 - 2 * hb])
    t, u, v = (x[:, order] * sign + (1 - sign) / 2).T
    net = np.asarray(cell["u_mm"]).reshape(3, 3, 3, 3).transpose(*order, 3)
    net = net[:, :: sign[1], :: sign[2]]
    # Differentiate the two rational endpoint interpolation polynomials.
    y = Poly([0, 1])

    def interp(values):
        return Poly.fit([0, 0.5, 1], values, 2, domain=[-1, 1])

    def jet(vals, weights):
        den = interp(weights)
        num = interp(vals * weights)
        return (num.deriv()(0) * den(0) - num(0) * den.deriv()(0)) / den(0) ** 2

    taper, *coeff = lift
    h = y * (1 - 2 * y) * (1 - y) ** 2
    m = (1 - y) ** 2
    mask = {-1: y, 0: Poly([1]), 1: 1 - y}[taper]
    du = np.zeros((len(x), 3, 3))
    delta = np.zeros((len(x), 3))
    for k in range(3):
        da = interp([jet(row[:, 0, k], np.ones(3)) for row in net])
        db = interp([jet(row[0, :, k], np.array([2, 1.25, 1])) for row in net])
        r = mask * (Poly(coeff) * db - da)
        delta[:, k] = r(t) * h(u) * m(v)
        du[:, k, order[0]] = r.deriv()(t) * h(u) * m(v)
        du[:, k, a] = sign[1] * r(t) * h.deriv()(u) * m(v)
        du[:, k, b] = sign[2] * r(t) * h(u) * m.deriv()(v)
    return delta, du


def sample(p, c, x, mat, lift):
    _, u, s, j = evaluate(
        p,
        c,
        x,
        mat,
        stresses=True,
        trace=True,
        point_cloud=True,
        field_weights=c["probe_weights"],
    )
    if lift:
        if len(lift) == 5:
            delta, du = correction(c, lift, x)
        else:
            from network_field import correction as network_correction

            delta, du = network_correction(c, lift, x)
        u += delta
        g = du @ np.linalg.inv(j)
        nu = mat["poisson"]
        s += (
            mat["young_mpa"]
            / (1 + nu)
            * (
                (g + g.transpose(0, 2, 1)) / 2
                + nu
                / (1 - 2 * nu)
                * np.trace(g, axis1=1, axis2=2)[:, None, None]
                * np.eye(3)
            )
        )
    dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return u, np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2)))


def check(study, reference, solution, rows):
    parents = {
        p["id"]: p
        for p in json.loads((study / "feature.json").read_text())["body"]["parents"]
    }
    mat = json.loads((study / "job.json").read_text())["material"]
    old, new = [json.loads(path.read_text()) for path in (reference, solution)]
    for key in ["c1_cell_pairs", "free_dofs", "cells", "q"]:
        if old[key] != new[key]:
            raise ValueError(key)
    lifts = {
        int(i): list(map(float, data))
        for i, *data in (line.split() for line in rows.read_text().splitlines())
    }
    distances = (0.01, 0.001, 0.0001, 0.00001)
    x = np.concatenate(
        [np.array(list(product([e, 0.5, 1 - e], repeat=3))) for e in distances]
    )
    for i, (base, c) in enumerate(
        zip(old["sampled_cells"], new["sampled_cells"], strict=True)
    ):
        for key in ["domain", "native_parent_id", "probe_weights"]:
            if c[key] != base[key]:
                raise ValueError(key)
        p = parents[c["native_parent_id"]]
        result = dict(cell=i, taper=lifts[i][0] if len(lifts.get(i, [])) == 5 else None)
        for key, cell, lift in [("before", base, None), ("after", c, lifts.get(i))]:
            _, vm = sample(p, cell, x, mat, lift)
            result[key] = vm.reshape(len(distances), -1).max(axis=1).tolist()
        yield result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("study", "reference", "solution", "rows"):
        cli.add_argument(k, type=Path)
    print(json.dumps(list(check(**vars(cli.parse_args()))), allow_nan=False))
