"""Diagnostic only. Move an internal C0 Bezier interface with fixed perimeter."""
import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np


def move(parent, axis, knot, fraction):
    """Convex homogeneous step toward one adjacent control plane."""
    if axis not in range(3) or not 0 < knot < 1 or abs(fraction) >= 1:
        raise ValueError("expected an internal knot and a step inside (-1,1)")
    for degree, knots in zip(parent["degrees"], parent["knots"], strict=True):
        if knots[:degree+1] != [[0, 1]]*(degree+1) or knots[-degree-1:] != [[1, 1]]*(degree+1):
            raise ValueError("unit clamped axes required")
    values = [Fraction(*v) for v in parent["knots"][axis]]
    if values.count(knot) != parent["degrees"][axis]:
        raise ValueError("expected a full C0 break")
    k = values.index(knot)-1
    net = np.asarray(parent["controls"], dtype=object).reshape(*parent["shape"], 4)
    if np.any(net[..., 3] <= 0):
        raise ValueError("positive weights required")
    src = np.moveaxis(net, axis, 0)
    if min(src.shape[1:3]) < 3:
        raise ValueError("no interior face controls")
    a, b = abs(fraction.numerator), fraction.denominator
    out = net*b
    dst = np.moveaxis(out, axis, 0)
    j = k + (1 if fraction > 0 else -1)
    dst[k, 1:-1, 1:-1] += a*(src[j, 1:-1, 1:-1]-src[k, 1:-1, 1:-1])
    return dict(parent, controls=out.reshape(-1, 4).tolist())


def compare(original, moved, cell, material, grid, neighbors):
    from sweep_gauge import probe
    from sample_nodal_fields import evaluate

    def sample(parent, x, chart):
        pos, _, _, jac = evaluate(parent, chart, x, material, stresses=True,
                                  trace=True, point_cloud=True)
        if not np.all(np.linalg.det(jac) > 0):
            raise ValueError("nonpositive sampled determinant")
        return pos, jac

    target, _ = sample(original, grid, cell)
    chart = dict(cell, domain=[[0, 1]]*3)
    bounds = np.array(cell["domain"])
    points = bounds[:, 0] + grid*(bounds[:, 1]-bounds[:, 0])
    for _ in range(15):
        pos, jac = sample(moved, points, chart)
        delta = target-pos
        if np.max(np.abs(delta)) <= 1e-10:
            hits = np.zeros(len(points), dtype=int)
            errors = []
            for other in neighbors:
                lo, hi = np.array(other["domain"]).T
                mask = ((points > lo) & (points < hi)).all(axis=1)
                hits += mask
                if mask.any():
                    local = (points[mask]-lo)/(hi-lo)
                    errors.append(probe(moved, other, material, local)["q2_error_mpa"])
            if not np.all(hits == 1):
                raise ValueError("ambiguous analysis cell")
            return dict(fixed=max(errors),
                        local=probe(moved, cell, material, grid)["q2_error_mpa"],
                        residual_mm=float(np.abs(delta).max()))
        points += np.linalg.solve(jac, delta[..., None])[..., 0]
        if not np.all((points > 0) & (points < 1)):
            raise ValueError("inverse left parent, cannot compare this stencil")
    raise ValueError("inverse did not converge")


def join(body, cells, first, second, axis):
    """Temporary two-parent chart for aligned complete matching traces."""
    parents = {p["id"]: p for p in body["parents"]}
    left, right = parents[first], parents[second]
    if first == second or left["degrees"] != right["degrees"]:
        raise ValueError("distinct parents of matching degrees required")
    def face(name, upper):
        return dict(parent=name, axis=axis, upper=upper, domain=[[[0, 1], [1, 1]]]*2)
    pair = [face(first, True), face(second, False)]
    if not any([link["first"], link["second"]] in (pair, pair[::-1])
               and not any(link["orientation"].values()) for link in body["interfaces"]):
        raise ValueError("aligned full interface required")
    knots = list(left["knots"])
    if any(knots[i] != right["knots"][i] for i in range(3) if i != axis):
        raise ValueError("unmatched tangent knots")
    def net(p):
        return np.moveaxis(np.array(p["controls"], dtype=object).reshape(*p["shape"], 4), axis, 0)
    a, b = net(left), net(right)
    a, b = a*b[0, 0, 0, 3], b*a[-1, 0, 0, 3]
    if not np.array_equal(a[-1], b[0]):
        raise ValueError("unmatched homogeneous traces")
    merged = np.moveaxis(np.concatenate([a, b[1:]]), 0, axis)
    d = left["degrees"][axis]
    values = []
    remapped = {}
    for offset, p in enumerate((left, right)):
        seq = [Fraction(*v) for v in p["knots"][axis]]
        if seq[:d+1] != [0]*(d+1) or seq[-d-1:] != [1]*(d+1):
            raise ValueError("unit clamped axes required")
        values.extend((v+offset)/2 for v in (seq[d+1:] if offset else seq[:-1]))
        for i, c in enumerate(cells):
            if c["native_parent_id"] == p["id"]:
                domain = list(c["domain"])
                domain[axis] = [(v+offset)/2 for v in domain[axis]]
                remapped[i] = dict(c, domain=domain)
    knots[axis] = [[v.numerator, v.denominator] for v in values]
    return dict(left, knots=knots, shape=merged.shape[:3],
                controls=merged.reshape(-1, 4).tolist()), remapped


def scan(study, cell, axis, knot, fractions, next_parent=None):
    root, index = study, cell
    body = json.loads((root / "feature.json").read_text())["body"]
    if body["embedded_edges"]:
        raise ValueError("embedded landmarks unsupported")
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    material = json.loads((root / "job.json").read_text())["material"]
    name = cells[index]["native_parent_id"]
    parent = next(p for p in body["parents"] if p["id"] == name)
    grid = np.array(list(product([.01, .5, .99], repeat=3)))
    selected = {i: c for i, c in enumerate(cells) if c["native_parent_id"] == name}
    if next_parent:
        if knot != Fraction(1, 2):
            raise ValueError("joined seam lies at 1/2")
        parent, selected = join(body, cells, name, next_parent, axis)
    for f in fractions:
        moved = move(parent, axis, knot, f)
        results = {}
        for i, c in selected.items():
            try:
                results[i] = compare(parent, moved, c, material, grid, selected.values())
            except (ValueError, np.linalg.LinAlgError) as err:
                results[i] = dict(refused=str(err))
        yield dict(step=str(f), parent=name, results=results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--next-parent")
    cli.add_argument("study", type=Path)
    cli.add_argument("cell", type=int)
    cli.add_argument("axis", type=int)
    cli.add_argument("knot", type=Fraction)
    cli.add_argument("fractions", nargs="+", type=Fraction)
    for result in scan(**vars(cli.parse_args())):
        print(json.dumps(result, allow_nan=False))
