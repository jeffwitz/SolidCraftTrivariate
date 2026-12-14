"""Diagnostic on sampled native cells. No stiffness solve or stress smoothing."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from sample_nodal_fields import evaluate


def probe(parent, cell, material, points, *, field_weights=None):
    """Compare Q2 interpolation and native rational coefficients under unit stress."""
    def sample(p, c):
        return evaluate(p, c, points, material, stresses=True, trace=True, point_cloud=True,
                        field_weights=field_weights)

    _, _, _, jac = sample(parent, cell)
    grid, _ = evaluate(parent, cell, np.array([0., .5, 1.]), material, stresses=False)
    controls = np.asarray(parent["controls"], dtype=float)
    anchor = grid[1, 1, 1]
    nu, young = material["poisson"], material["young_mpa"]
    rows = []
    for axis in range(3):
        target = np.diag(np.eye(3)[axis])
        strain = ((1 + nu) * target - nu * np.eye(3)) / young
        nodal = (grid - anchor) @ strain
        _, _, q2, _ = sample(parent, dict(cell, u_mm=nodal.reshape(-1, 3)))
        # Under uniaxial tension with positive Poisson ratio the displacement
        # map itself has positive determinant (+,-,-). Evaluate it directly
        # to avoid cancellation from subtracting nearly equal Jacobians.
        if not 0 < nu < .5:
            raise ValueError("uniaxial displacement-map diagnostic requires 0 < nu < 0.5")
        moved = controls.copy()
        moved[:, :3] = (controls[:, :3] - controls[:, 3:] * anchor) @ strain
        _, _, _, shifted = sample(dict(parent, controls=moved), cell)
        grad = shifted @ np.linalg.inv(jac)
        eps = (grad + grad.transpose(0, 2, 1)) / 2
        iso = young / (1 + nu) * (eps + np.eye(3) * (
            nu / (1 - 2*nu) * np.trace(eps, axis1=1, axis2=2))[:, None, None])
        rows.append((np.linalg.norm(q2-target, axis=(1, 2)), np.linalg.norm(iso-target, axis=(1, 2))))
    return dict(parent=parent["id"], condition=float(np.linalg.cond(jac).max()),
                q2_error_mpa=float(np.max(np.array(rows)[:, 0])),
                native_error_mpa=float(np.max(np.array(rows)[:, 1])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    root = args.study
    body = json.loads((root / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    material = json.loads((root / "job.json").read_text())["material"]
    solution = json.loads((root / "solution/result.json").read_text())
    points = np.array(list(product([.01, .5, .99], repeat=3)))
    results = [dict(cell=i, **probe(parents[c["native_parent_id"]], c, material, points))
               for i, c in enumerate(solution["sampled_cells"])]
    print(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main()
