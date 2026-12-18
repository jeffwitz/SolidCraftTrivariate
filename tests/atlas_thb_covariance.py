"""Optional integration replay on a materialized atlas + its baseline solution."""

import argparse
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
import physical_thb as mech
from affine_space import basis
from atlas_thb.domain import Atlas
from atlas_thb.solve import solve
from residual_sweep import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("atlas", "job", "baseline", "kernel"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    job = json.loads(args.job.read_text())
    sol = json.loads(args.baseline.read_text())
    _, _, _, (points, rows, _), _ = audit.read(args.atlas)
    links = [
        tuple(map(int, line.split()[1:4]))
        for line in args.atlas.read_text().splitlines()
        if line.startswith("A ")
    ]
    scale = Fraction(1, 2)
    rotation = np.roll(np.eye(3), 1, axis=0)
    shift = np.random.default_rng(20261218).normal(size=3)
    pts = {
        i: (x * scale, y * scale, z * scale, w) for i, (x, y, z, w) in points.items()
    }
    other = Atlas(pts, rows, links)
    job["loads"][0]["vector_mpa"] = rotation @ job["loads"][0]["vector_mpa"]
    moved = solve(
        other, job, q=sol["order"], kernel=args.kernel, axes=rotation, origin=shift
    )
    assert moved["thb"] == sol["thb"] and moved["free_dofs"] == sol["free_dofs"]
    s = float(scale)
    for key, power in [("volume_mm3", 3), ("strain_energy_n_mm", 3), ("area_mm2", 2)]:
        np.testing.assert_allclose(moved[key], sol[key] * s**power, rtol=1e-7)
    mat = job["material"]
    # Evaluate interior points in every chart, independently of any FEM probes.
    x = np.vstack(
        [
            basis(c, np.full((1, 3), 0.5), positions_only=True)
            for c in other.cells.values()
        ]
    )
    x = (x + np.asarray(other.lo, float)) / s
    a, b = mech.evaluator(sol)(x, mat)
    u, v = mech.evaluator(moved)(x @ rotation.T * s + shift, mat)
    np.testing.assert_allclose(u, a @ rotation.T * s, atol=1e-9, rtol=1e-6)
    np.testing.assert_allclose(v, rotation @ b @ rotation.T, atol=1e-7, rtol=1e-6)
    print("transformed chart checks passed", len(x))


if __name__ == "__main__":
    main()
