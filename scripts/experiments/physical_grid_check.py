"""Engineering diagnostics on the assembled physical spline, without stress recovery."""

import json
from pathlib import Path
import numpy as np
from native_analysis.traction_jump import measure
from physical_grid import field, sampler, grid, load_trial
from trace_load_check import audit


def audit_grid(folder, name, order, center=None):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    sol = load_trial(folder / (name + ".json"))
    body = read("feature")["body"]
    job = read("job")
    mat = job["material"]
    evaluate = sampler(sol)

    def face(p, c, x, material, **kwargs):
        return evaluate(c, x, material)

    def load(parents, cells, plans, i, x, material):
        return evaluate(cells[i], x, material)

    report = measure(body, sol, mat, order=order, evaluator=face)
    rows = report.pop("faces")
    report.update(
        count=len(rows),
        max_jump=max((r["vm_jump_mpa"] for r in rows), default=None),
        max_tensor=max((r["tensor_jump_mpa"] for r in rows), default=None),
        loaded=audit(folder, name, 8, evaluator=load),
    )
    # Include the exact edges, including zero determinant locations.
    offsets = [0.05, 0.001, 1e-5, 1e-7, 0.0]
    x = np.vstack([grid(*([[t, 0.5, 1 - t]] * 3)) for t in offsets])
    peaks = []
    for c in sol["sampled_cells"]:
        stress = evaluate(c, x, mat)[2]
        dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        peaks.append(
            np.sqrt(1.5 * (dev**2).sum((1, 2))).reshape(len(offsets), -1).max(1)
        )
    report.update(
        offsets=offsets,
        peak=np.max(peaks, 0).tolist(),
        worst=np.argmax(peaks, 0).tolist(),
    )
    if center is not None:
        report["local"] = submodel(folder, name, sol, job, np.asarray(center, float))
    return report


def submodel(folder, name, sol, job, center):
    """Same conditional FEM screen as trace_submodel for a known interior box."""
    from trace_submodel import Transfer, Box, vm

    radii = [0.5, 1.0, 2.0]
    depths = [0.0, 0.1]
    check = Transfer(folder, name, center, max(radii))
    sol["coefficients"] = np.asarray(sol["coefficients"])
    mat = job["material"]

    def displacement(x):
        for _ in check.locate(x):
            pass
        return field(sol, x, mat)[0]

    traction = np.array(job["loads"][0]["vector_mpa"])
    points = center - np.outer(depths, [0, 0, 1])
    displacement(points)
    stress = field(sol, points, mat)[1]
    candidate = np.array(list(map(vm, stress)))
    defect = float(np.linalg.norm(stress[0, :, 2] - traction))
    comparisons = []
    for n in (3, 5, 7):
        model = Box(n, mat)
        comparisons.append(
            [
                list(
                    map(
                        vm,
                        model.solve(
                            center, np.eye(3), r, displacement, traction, depths
                        ),
                    )
                )
                for r in radii
            ]
        )
    fine = np.array(comparisons)[-2:, -2:]
    errors = [
        defect,
        abs(np.diff(fine, axis=0)).max(),
        abs(np.diff(fine, axis=1)).max(),
        abs(fine - candidate).max(),
    ]
    return dict(
        center=center.tolist(),
        depths=depths,
        vm=candidate.tolist(),
        traction_error=defect,
        radii=radii,
        bricks=[3, 5, 7],
        fem=comparisons,
        passed=bool(max(errors) <= 0.1),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("name")
    parser.add_argument("--order", type=int, default=12)
    parser.add_argument("--center", nargs=3, type=float)
    a = parser.parse_args()
    print(json.dumps(audit_grid(**vars(a)), allow_nan=False))
