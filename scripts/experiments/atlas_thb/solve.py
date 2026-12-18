"""Physical Q2 THB over an audited, materialized cubic atlas. No fitted lift."""

import argparse
import json
from pathlib import Path
from time import monotonic
import numpy as np
import physical_thb as mech
import physical_thb_integration as integration
from mixed_physical import check_job
from atlas_thb.domain import read


def moments(atlas, hierarchy, q, load_q, kernel):
    frame, _, lay = hierarchy
    start = np.array(lay["offsets"])
    cells = list(atlas.cells.values())
    if kernel:
        m, n = integration.native_moments(cells, frame, lay, q, start, kernel)
    else:
        m = np.zeros((start[-1], 125))
        n = integration.add_moments(cells, frame, lay, q, start, m)
    if not np.isfinite(m).all() or m[:, 0].min() < 0 or m[:, 0].sum() <= 0:
        raise ValueError("invalid volume moments")
    f = np.zeros((start[-1], 27))
    for i, k, z in atlas.caps[1]:
        for x, w in integration.panels(atlas.cells[i], frame, lay, load_q, (k, z)):
            level, row, t = integration.locate_leaf(frame, lay, x)
            v, _ = mech.pg.shapes(t, frame["h"])
            np.add.at(f, start[level] + row, v * w[:, None])
    if not np.isfinite(f).all() or f.sum() <= 0:
        raise ValueError("invalid loaded area")
    return np.split(m, start[1:-1]), np.split(f, start[1:-1]), n


def solve(
    atlas,
    job,
    *,
    count=21,
    depth=5,
    budget=65000,
    q=6,
    kernel=None,
    axes=None,
    origin=None,
):
    check_job(job)
    if not isinstance(q, int) or not 4 <= q <= 23:
        raise ValueError("invalid Gauss order")
    rot = np.asarray(axes if axes is not None else np.eye(3), float)
    ref = np.asarray(origin if origin is not None else np.zeros(3), float)
    if (
        rot.shape != (3, 3)
        or ref.shape != (3,)
        or not np.isfinite(ref).all()
        or not np.allclose(rot.T @ rot, np.eye(3), rtol=0, atol=mech.pg.GRID_MARGIN)
        or not np.linalg.det(rot) > 0
    ):
        raise ValueError("rigid placement required")
    start = monotonic()
    hierarchy, info = atlas.hierarchy(count, depth, budget)
    m, f, n = moments(atlas, hierarchy, q, max(q, job["order"]), kernel)
    frame, masks, lay = hierarchy
    frame = dict(frame, axes=rot)
    sol = mech.compute(
        frame, masks, lay, job, m, f, n, q, 0.001, start, kernel=kernel, max_dofs=budget
    )
    sol["frame"]["origin"] = (ref + rot @ np.array(atlas.lo, float)).tolist()
    sol["automatic"] = info
    sol["quadrature"] = "composite panel Gauss on cubic tensor and Duffy charts"
    if sol["free_dofs"] > info["site_bound"] or not sol["strain_energy_n_mm"] > 0:
        raise ValueError("inconsistent THB solve")
    return sol


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("atlas", "job", "output"):
        parser.add_argument(name, type=Path)
    for name, value in [("count", 21), ("depth", 5), ("budget", 65000), ("q", 6)]:
        parser.add_argument("--" + name, type=int, default=value)
    parser.add_argument("--kernel", type=Path)
    a = parser.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    sol = solve(
        read(a.atlas),
        json.loads(a.job.read_text()),
        count=a.count,
        depth=a.depth,
        budget=a.budget,
        q=a.q,
        kernel=a.kernel,
    )
    data = json.dumps(sol, allow_nan=False)
    with a.output.open("x") as out:
        out.write(data + "\n")


if __name__ == "__main__":
    main()
