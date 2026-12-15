"""Probe one synchronized mode at fixed physical points, without solving."""
import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
from gauge_directions import directions
from sweep_gauge import retime, probe
from sample_nodal_fields import evaluate


def scan(root, index, speeds):
    body = json.loads((root / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    material = json.loads((root / "job.json").read_text())["material"]
    mode = list(directions(body))[index]
    grid = np.array(list(product([.01, .5, .99], repeat=3)))
    for speed in speeds:
        if speed <= 0:
            raise ValueError("speed must be positive")
        rows = []
        for i, cell in enumerate(cells):
            name = cell["native_parent_id"]
            original = moved = parents[name]
            points = grid.copy()
            for axis in range(3):
                if (name, axis) not in mode:
                    continue
                if cell["domain"][axis] != [0, 1]:
                    raise ValueError("split analysis interval requires transport")
                ratio = speed**mode[name, axis]
                moved = retime(moved, axis, ratio)
                t = points[:, axis]
                points[:, axis] = t/(float(ratio)*(1-t)+t)
            if moved is original:
                continue
            def position(parent, x):
                return evaluate(parent, cell, x, material, stresses=True,
                                trace=True, point_cloud=True)[0]
            delta = position(moved, points) - position(original, grid)
            rows.append(dict(cell=i, drift_mm=float(np.abs(delta).max()),
                             **probe(moved, cell, material, points)))
        if not rows:
            raise ValueError("no affected cells")
        yield dict(speed=str(speed), cells=len(rows),
                   drift_mm=max(r["drift_mm"] for r in rows),
                   worst=max(rows, key=lambda r: r["q2_error_mpa"]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("mode", type=int)
    cli.add_argument("speeds", nargs="+", type=Fraction)
    args = cli.parse_args()
    for row in scan(args.study, args.mode, args.speeds):
        print(json.dumps(row, allow_nan=False), flush=True)
