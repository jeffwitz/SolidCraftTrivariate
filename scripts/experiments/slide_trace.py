"""Experimental trace motion. No persistent geometry or field update."""
import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np


def slide(parent, axis, seam, step, sides):
    """Move a C0 seam along parallel boundary rulings. Keep opposite faces fixed."""
    if sorted([axis, *sides]) != [0, 1, 2] or abs(step) >= 1:
        raise ValueError("two transverse sides and a step inside (-1,1) required")
    for d, ks in zip(parent["degrees"], parent["knots"], strict=True):
        if ks[:d+1] != [[0, 1]]*(d+1) or ks[-d-1:] != [[1, 1]]*(d+1):
            raise ValueError("expected unit clamped axes")
    knots = [Fraction(*v) for v in parent["knots"][axis]]
    d = parent["degrees"][axis]
    if not 0 < seam < 1 or knots.count(seam) != d:
        raise ValueError("expected C0 break")
    k = knots.index(seam)-1
    order = [axis, *sides, 3]
    src = np.array(parent["controls"], dtype=object).reshape(*parent["shape"], 4)
    if np.any(src[..., 3] <= 0):
        raise ValueError("positive weights required")
    net = src.transpose(order)
    for i, upper in enumerate(sides.values(), 1):
        if upper:
            net = np.flip(net, axis=i)
    # Test the two complete skins with integer cross products. Constant
    # weights along a ruling make positive differences sufficient.
    direction = net[-1, 0, 0, :3]-net[0, 0, 0, :3]
    for face in (net[:, 0], net[:, :, 0]):
        diff = np.diff(face, axis=0)
        if np.any(diff[..., 3]):
            raise ValueError("varying weights along ruling")
        for v in diff[..., :3].reshape(-1, 3):
            if v @ direction <= 0 or any(v[i]*direction[j] != v[j]*direction[i]
                                         for i, j in ((0, 1), (0, 2), (1, 2))):
                raise ValueError("boundary is not a monotone parallel ruling")
    a, b = abs(step.numerator), step.denominator
    out = net*b
    # Interpolate toward the adjacent break, preserving each side's
    # internal spacing by a piecewise linear hat on the control indices.
    j = k+d if step > 0 else k-d
    if k < d or k+d >= len(net) or knots.count(knots[k]) < d or knots.count(knots[k+d+1]) < d:
        raise ValueError("adjacent Bezier spans required")
    delta = net[j]-net[k]
    out *= d
    for i in range(k-d+1, k+d):
        out[i, :-1, :-1] += a*(d-abs(i-k))*delta[:-1, :-1]
    for face in (out[:, 0], out[:, :, 0]):
        if np.any(np.diff(face[..., :3], axis=0) @ direction <= 0):
            raise ValueError("ruling would reverse")
    for i, upper in enumerate(sides.values(), 1):
        if upper:
            out = np.flip(out, axis=i)
    return dict(parent, controls=out.transpose(np.argsort(order)).reshape(-1, 4).tolist())


def supports(cells, axis, seam, destination):
    """Shift a common Q2 support break, retaining the original geometry."""
    if axis not in range(3) or not 0 < seam < 1 or not 0 < destination < 1:
        raise ValueError("invalid break")
    result = []
    for c in cells:
        bounds = np.array(c["domain"], dtype=float)
        if seam not in bounds[axis]:
            raise ValueError("expected a common two-layer partition")
        bounds[axis, bounds[axis] == seam] = destination
        if bounds[axis, 1] <= bounds[axis, 0]:
            raise ValueError("inverted support")
        result.append(dict(c, domain=bounds.tolist()))
    return result


def assess(parent, cells, material, axis, seam, step, sides, grid):
    from interface_gauge import compare
    if sides:
        moved = slide(parent, axis, seam, step, sides)
        neighbors = cells
    else:
        moved = parent
        neighbors = supports(cells, axis, float(seam), float(step))
    return [compare(parent, moved, c, material, grid, neighbors)["fixed"] for c in cells]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("cell", type=int)
    cli.add_argument("axis", type=int)
    cli.add_argument("seam", type=Fraction)
    cli.add_argument("--skins", nargs=2, choices=["lo", "hi"])
    cli.add_argument("--grid", nargs="+", type=float, default=[.01, .5, .99])
    cli.add_argument("steps", nargs="+", type=Fraction)
    args = cli.parse_args()
    body = json.loads((args.study / "feature.json").read_text())["body"]
    cells = json.loads((args.study / "solution/result.json").read_text())["sampled_cells"]
    material = json.loads((args.study / "job.json").read_text())["material"]
    name = cells[args.cell]["native_parent_id"]
    parent = next(p for p in body["parents"] if p["id"] == name)
    selected = [c for c in cells if c["native_parent_id"] == name]
    sides = {}
    if args.skins:
        if body["embedded_edges"]:
            cli.error("embedded landmarks unsupported")
        axes = sorted(set(range(3))-{args.axis})
        sides = {i: s == "hi" for i, s in zip(axes, args.skins, strict=True)}
        for link in body["interfaces"]:
            for face in [link["first"], link["second"]]:
                if face["parent"] == name and sides.get(face["axis"]) == face["upper"]:
                    cli.error("moving side is shared")
    grid = np.array(list(product(args.grid, repeat=3)))
    for step in args.steps:
        try:
            values = assess(parent, selected, material, args.axis, args.seam, step, sides, grid)
            print(json.dumps(dict(step=str(step), errors=values), allow_nan=False))
        except (ValueError, np.linalg.LinAlgError) as err:
            print(json.dumps(dict(step=str(step), refused=str(err))))
