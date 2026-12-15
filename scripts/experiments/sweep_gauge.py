"""Explore an exact projective speed change on one native Bezier direction.

This evaluates local affine interpolation, never edits or couples the atlas.
The matching chart needs the same parameter change on a shared tangent.
"""
import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_analysis"))
from affine_probe import probe


def retime(parent, axis, speed):
    """Compose with t -> a*t/(1-t+a*t), using integer homogeneous scales."""
    p = parent["degrees"][axis]
    if speed <= 0 or parent["shape"][axis] != p + 1:
        raise ValueError("positive speed and a single Bezier span required")
    net = np.asarray(parent["controls"], dtype=object).reshape(*parent["shape"], 4)
    factors = [speed.numerator**i * speed.denominator**(p-i) for i in range(p+1)]
    shape = [1]*4
    shape[axis] = p+1
    scaled = net * np.array(factors, dtype=object).reshape(shape)
    return dict(parent, controls=scaled.reshape(-1, 4).tolist())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("cell", type=int)
    cli.add_argument("axis", type=int, choices=range(3))
    cli.add_argument("--point", type=float, nargs=3, required=True)
    args = cli.parse_args()
    body = json.loads((args.study / "feature.json").read_text())["body"]
    solution = json.loads((args.study / "solution/result.json").read_text())
    cell = solution["sampled_cells"][args.cell]
    parent = next(p for p in body["parents"] if p["id"] == cell["native_parent_id"])
    if cell["domain"][args.axis] != [0, 1] or args.point[args.axis] not in (0, 1):
        cli.error("compare a fixed endpoint on a full unit span")
    material = json.loads((args.study / "job.json").read_text())["material"]
    for a in map(Fraction, ("1/4", "1/2", "3/4", "1", "5/4", "3/2", "2", "4")):
        result = probe(retime(parent, args.axis, a), cell, material, np.array([args.point]))
        print(a, float(a/(1+a)), result["condition"], result["q2_error_mpa"])
