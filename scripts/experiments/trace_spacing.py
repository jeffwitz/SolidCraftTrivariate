"""Estimate a common field break maximizing the shortest relative arc."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np


def balance(lines):
    lengths = np.linalg.norm(np.diff(lines, axis=1), axis=-1)
    if not np.all(np.isfinite(lengths)) or np.any(lengths.sum(axis=1) <= 0):
        raise ValueError("unresolved or collapsed path")
    arcs = np.cumsum(lengths, axis=1)
    ratios = arcs/arcs[:, -1:]
    score = np.minimum(ratios, 1-ratios).min(axis=0)
    k = int(score.argmax())
    return dict(step=(k+1)/len(score), paths=len(arcs),
                initial=float(score[len(score)//2-1]), balanced=float(score[k]))


def paths(root, index, axis, segments):
    from trace_component import component
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_analysis"))
    from sample_nodal_fields import evaluate
    body = json.loads((root / "feature.json").read_text())["body"]
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    start = cells[index]["native_parent_id"]
    group = component(body, start, axis)
    chart = dict(domain=[[0, 1]]*3, u_mm=np.zeros((27, 3)))
    for p in body["parents"]:
        if p["id"] not in group:
            continue
        d, sign = group[p["id"]]
        grid = [[0., .5, 1.]]*3
        grid[d] = np.linspace(0, 1, segments+1)[::sign]
        points = np.array(list(product(*grid)))
        xyz, _ = evaluate(p, chart, points, {}, stresses=False, point_cloud=True)
        shape = [len(v) for v in grid]+[3]
        yield from np.moveaxis(xyz.reshape(shape), d, 2).reshape(-1, segments+1, 3)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("cell", type=int)
    cli.add_argument("axis", type=int)
    args = cli.parse_args()
    for n in (64, 128):
        print(json.dumps(balance(list(paths(args.study, args.cell, args.axis, n)))))
