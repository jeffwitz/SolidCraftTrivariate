"""Cross a locally balanced ruled seam with a transported Q2 field break."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from interface_gauge import compare
from slide_trace import slide, supports
from trace_component import run
from trace_spacing import paths, balance


def metrics(parent, axis, seam):
    from sweep_gauge import probe
    from sample_nodal_fields import evaluate
    chart = dict(domain=[[0, 1]]*3, u_mm=np.zeros((27, 3)))
    grid = [[.001, .5, .999]]*3
    grid[axis] = [0., float(seam), 1.]
    pts = np.array(list(product(*grid)))
    xyz, _ = evaluate(parent, chart, pts, {}, stresses=False, point_cloud=True)
    lines = np.moveaxis(xyz.reshape(3, 3, 3, 3), axis, 2).reshape(-1, 3, 3)
    lengths = np.linalg.norm(np.diff(lines, axis=1), axis=-1)
    grid = np.array(list(product([.001, .01, .5, .99, .999], repeat=3)))
    _, _, _, jac = evaluate(parent, chart, grid, dict(young_mpa=1, poisson=.3),
                             stresses=True, trace=True, point_cloud=True)
    return float((lengths.min(axis=1)/lengths.sum(axis=1)).min()), float(np.linalg.cond(jac).max())


def choose(parent, axis, seam, sides):
    slide(parent, axis, seam, Fraction(0), sides)  # Validate even if no trial improves.
    initial, condition = metrics(parent, axis, seam)
    best = initial, condition, Fraction(0), parent
    for i in range(-8, 9):
        try:
            step = Fraction(i, 32)
            moved = slide(parent, axis, seam, step, sides)
            quality, cond = metrics(moved, axis, seam)
            if cond <= condition and quality > best[0]:
                best = quality, cond, step, moved
        except (ValueError, np.linalg.LinAlgError):
            continue
    return best


def main(root, index, axis, seam, sides, field, extra):
    body = json.loads((root / "feature.json").read_text())["body"]
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    material = json.loads((root / "job.json").read_text())["material"]
    name = cells[index]["native_parent_id"]
    parent = next(p for p in body["parents"] if p["id"] == name)
    selected = {i: c for i, c in enumerate(cells) if c["native_parent_id"] == name}
    if body["embedded_edges"] or axis == field:
        raise ValueError("expected independent directions and no embedded edges")
    for link in body["interfaces"]:
        for face in [link["first"], link["second"]]:
            if face["parent"] == name and sides.get(face["axis"]) == face["upper"]:
                raise ValueError("moving side is shared")
    quality, cond, step, moved = choose(parent, axis, seam, sides)
    spacing = balance(list(paths(root, index, field, 128)))
    print(json.dumps(dict(original=metrics(parent, axis, seam), candidate=[quality, cond],
                          slide=str(step), spacing=spacing)), flush=True)
    samples = [.001, .01, .5, .99, .999]
    grid = np.array(list(product(samples, repeat=3)))
    for row in run(root, index, field, [.5, spacing["step"], *extra], samples):
        neighbors = supports(selected.values(), field, .5, row["step"])
        for shift, chart in [(0, parent), (step, moved)]:
            errors = row["errors"].copy()
            try:
                local = {i: compare(parent, chart, c, material, grid, neighbors)
                         for i, c in selected.items()}
                errors.update({i: r["fixed"] for i, r in local.items()})
                print(json.dumps(dict(field=row["step"], slide=str(shift),
                                      count=len(errors), peak=max(errors.values()),
                                      median=float(np.median(list(errors.values()))),
                                      residual=max(r["residual_mm"] for r in local.values()),
                                      errors=errors), allow_nan=False), flush=True)
            except (ValueError, np.linalg.LinAlgError) as err:
                print(json.dumps(dict(field=row["step"], slide=str(shift), refused=str(err))))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("index", type=int)
    cli.add_argument("axis", type=int)
    cli.add_argument("seam", type=Fraction)
    cli.add_argument("field", type=int)
    cli.add_argument("skins", nargs=2, choices=["lo", "hi"])
    cli.add_argument("extra", nargs="*", type=float)
    a = cli.parse_args()
    sides = dict(zip(sorted(set(range(3))-{a.axis}), [s == "hi" for s in a.skins], strict=True))
    main(a.study, a.index, a.axis, a.seam, sides, a.field, a.extra)
