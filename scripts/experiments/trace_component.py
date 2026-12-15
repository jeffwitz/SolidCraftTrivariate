"""Transport a two-layer field partition over compatible native interfaces."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np


def component(body, start, axis):
    if body["embedded_edges"] or axis not in range(3):
        raise ValueError("unsupported transport")
    found = {start: (axis, 1)}
    todo = [start]
    while todo:
        name = todo.pop()
        direction, sign = found[name]
        for link in body["interfaces"]:
            for reverse in [False, True]:
                a, b = link["first"], link["second"]
                if reverse:
                    a, b = b, a
                if a["parent"] != name or direction == a["axis"]:
                    continue
                i = [t for t in range(3) if t != a["axis"]].index(direction)
                orient = link["orientation"]
                j = 1-i if orient["swap"] else i
                flip = orient[("flip_first", "flip_second")[j if reverse else i]]
                if any(domain != [[0, 1], [1, 1]] for domain in
                       [a["domain"][i], b["domain"][j]]):
                    raise ValueError("partial interval on sliding coordinate")
                target = [t for t in range(3) if t != b["axis"]][j]
                value = target, -sign if flip else sign
                other = b["parent"]
                if other not in found:
                    found[other] = value
                    todo.append(other)
                elif found[other] != value:
                    raise ValueError("inconsistent orientation cycle")
    return found


def run(root, index, axis, steps, samples):
    from slide_trace import supports
    from sweep_gauge import probe

    body = json.loads((root / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    material = json.loads((root / "job.json").read_text())["material"]
    group = component(body, cells[index]["native_parent_id"], axis)
    grid = np.array(list(product(samples, repeat=3)))
    for step in steps:
        rows = {}
        for i, c in enumerate(cells):
            name = c["native_parent_id"]
            if name not in group:
                continue
            d, sign = group[name]
            t = step if sign > 0 else 1-step
            bounds = np.array(c["domain"])
            if tuple(bounds[d]) not in [(0, .5), (.5, 1)]:
                raise ValueError("expected two equal layers")
            params = bounds[:, 0]+grid*(bounds[:, 1]-bounds[:, 0])
            errors = []
            hits = 0
            for lo, hi in [(0, .5), (.5, 1)]:
                chart = bounds.copy()
                chart[d] = lo, hi
                field, = supports([dict(c, domain=chart.tolist())], d, .5, t)
                a, b = np.array(field["domain"]).T
                inside = (params[:, d] > a[d]) & (params[:, d] < b[d])
                hits += int(inside.sum())
                if inside.any():
                    local = (params[inside]-a)/(b-a)
                    errors.append(probe(parents[name], field, material, local)["q2_error_mpa"])
            if hits != len(grid):
                raise ValueError("sample on a field break")
            rows[i] = max(errors)
        yield dict(step=step, parents=len(group), worst=max(rows, key=rows.get), errors=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("cell", type=int)
    cli.add_argument("axis", type=int)
    cli.add_argument("steps", nargs="+", type=float)
    cli.add_argument("--grid", nargs="+", type=float, default=[.01, .5, .99])
    args = cli.parse_args()
    for row in run(args.study, args.cell, args.axis, args.steps, args.grid):
        print(json.dumps(row, allow_nan=False), flush=True)
