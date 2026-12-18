"""Read-only integration check on the audited retiled body; no saved field input."""

import sys
from pathlib import Path

import numpy as np

from replay_turn import load
from star import Star
from test_star import patch, check_rank
from test_turn import moved


def inputs(folder):
    body = load(
        folder / "feature.json",
        "ae8c9096b4f23227338fba62a585531ac37d6104c598a86970a08cb47d8be1f9",
    )["body"]
    cells = load(
        folder / "auto.json",
        "9b05d8d27a3a29ebc09bd2c0c5f03ac0ff496344348dc3b39d8226429a773b5b",
    )["sampled_cells"]
    mat = load(
        folder / "job.json",
        "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f",
    )["material"]
    return body, cells, mat


def replay(folder):
    body, cells, mat = inputs(folder)
    first = Star(body, cells, 16)
    copy = Star(moved(body), cells, 16)
    if first.maps != copy.maps or first.columns != copy.columns:
        raise AssertionError("transformation")
    check_rank(first)
    print("cells", first.ids, "columns", len(first.columns), flush=True)
    for mesh, scale in [(first, 1), (copy, 2)]:
        previous = None
        for order in (16, 20):
            sol = patch(mesh, order, mat["young_mpa"], mat["poisson"])
            print(
                "scale",
                scale,
                "order",
                order,
                "energy",
                sol.work,
                "residual",
                sol.residual,
                flush=True,
            )
            if previous is not None:
                np.testing.assert_allclose(sol.work, previous, atol=0, rtol=1e-8)
            previous = sol.work
        if scale == 1:
            initial = previous
        else:
            np.testing.assert_allclose(previous, initial * [8, 8, 2], atol=0, rtol=1e-8)
    print("PASS: local Neumann only")


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
