"""One-sided affine checks and sampled stresses at matching interior points."""

import argparse, json, sys
from itertools import product
from pathlib import Path
import numpy as np
from local_weight_probe import layer

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_analysis"))
from affine_probe import probe
from sample_nodal_fields import evaluate


def weights(axis, flip):
    t = np.indices((3, 3, 3))[axis].reshape(-1) / 2
    return 1 + (1 - t if flip else t) ** 2


def check(study, index, axis, solution, eps):
    body = json.loads((study / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    job = json.loads((study / "job.json").read_text())["material"]
    ref = json.loads((study / "solution/result.json").read_text())
    target = json.loads(solution.read_text()) if solution else None
    if target:
        for key in ["free_dofs", "c1_cell_pairs", "cells", "q"]:
            if target[key] != ref[key]:
                raise ValueError(key)
    selected = {i: weights(a, f) for i, a, f in layer(study, index, axis)}
    grid = np.array(list(product([eps, 0.5, 1 - eps], repeat=3)))
    for i, base in enumerate(ref["sampled_cells"]):
        p = parents[base["native_parent_id"]]
        w = selected.get(i)
        if not target and w is None:
            continue
        row = dict(cell=i)
        if target:
            new = target["sampled_cells"][i]
            if (
                new["domain"] != base["domain"]
                or new["native_parent_id"] != p["id"]
                or not np.array_equal(
                    new["probe_weights"], np.ones(27) if w is None else w
                )
            ):
                raise ValueError("incompatible result")
        for k, weight in enumerate([None, w]):
            if target:
                c = [base, new][k]
                _, u, s, _ = evaluate(
                    p,
                    c,
                    grid,
                    job,
                    stresses=True,
                    trace=True,
                    point_cloud=True,
                    field_weights=weight,
                )
                dev = s - np.trace(s, axis1=-2, axis2=-1)[:, None, None] * np.eye(3) / 3
                row["vm" + str(k)] = float(
                    np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))).max()
                )
                row["u" + str(k)] = float(np.linalg.norm(u, axis=1).max())
            elif w is not None:
                row["affine" + str(k)] = probe(
                    p, base, job, grid, field_weights=weight
                )["q2_error_mpa"]
        yield row


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("index", type=int)
    cli.add_argument("axis", type=int)
    cli.add_argument("--solution", type=Path)
    cli.add_argument("--eps", type=float, default=0.001)
    rows = list(check(**vars(cli.parse_args())))
    print(json.dumps(rows, allow_nan=False))
