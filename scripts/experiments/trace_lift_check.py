"""Check physical stresses on either side, off the fitting grid."""

from trace_lift import evaluate, correction, mismatch
import json, sys
import numpy as np
from itertools import product
from pathlib import Path
from native_analysis.traction_jump import measure


def sample(parents, cells, plans, i, x, mat):
    boundary = ((x == 0) | (x == 1)).sum(axis=1)
    if boundary.any() and (
        not (boundary == 1).all()
        or not any(np.all(x[:, k] == side) for k in range(3) for side in [0, 1])
    ):
        raise ValueError("use open cells or one open face per call")
    cell = cells[i]
    if "field_degrees" in cell:
        from affine_space import evaluate_field

        return evaluate_field(cell, x, mat, stresses=True, trace=True)
    xyz, u, s, jac = evaluate(
        parents[cell["native_parent_id"]],
        cell,
        x,
        mat,
        point_cloud=True,
        stresses=True,
        trace=True,
    )
    for f in plans.get(i, []):
        k, side, b, *_ = f
        coeff = np.vstack((cell["u_mm"], cells[b]["u_mm"]))
        if np.any((x == 0) | (x == 1)):
            if not (x[:, k] == side).all():
                continue
            g = np.zeros_like(jac)
            g[:, :, k] = mismatch(parents, cells, i, f, np.delete(x, k, 1)) @ coeff
        else:
            delta, grad = correction(parents, cells, i, f, x)
            u += delta @ coeff
            g = coeff.T @ grad
        v = g @ np.linalg.inv(jac)
        strain = (v + v.transpose(0, 2, 1)) / 2
        nu = mat["poisson"]
        s += (
            mat["young_mpa"]
            / (1 + nu)
            * (
                strain
                + nu
                / (1 - 2 * nu)
                * np.trace(strain, axis1=1, axis2=2)[:, None, None]
                * np.eye(3)
            )
        )
    return xyz, u, s, jac


def check(folder, name):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    body = read("feature")["body"]
    sol = read(name)
    cells = sol["sampled_cells"]
    plans = {int(k): v for k, v in sol["face_extensions"].items()}
    mat = read("job")["material"]
    parents = {p["id"]: p for p in body["parents"]}
    idx = {id(c): i for i, c in enumerate(cells)}
    corrected = {(i, f[0], f[1]) for i, v in plans.items() for f in v}

    def trace(p, c, x, material, **kwargs):
        return sample(parents, cells, plans, idx[id(c)], x, mat)

    faces = measure(body, sol, mat, order=4, evaluator=trace)["faces"]

    def hit(f):
        return tuple(f["first"]) in corrected or tuple(f["second"]) in corrected

    def stats(group):
        return dict(
            count=len(group),
            max_jump=max(f["vm_jump_mpa"] for f in group),
            max_tensor_jump_mpa=max(f["tensor_jump_mpa"] for f in group),
            max_u_jump_mm=max(f["max_u_jump_mm"] for f in group),
            traction_rms=float(
                np.sqrt(
                    np.average(
                        [f["rms_mpa"] ** 2 for f in group],
                        weights=[f["area_mm2"] for f in group],
                    )
                )
            ),
        )

    from trace_check import split_coverage

    selected = {
        frozenset((tuple(x[:3]), tuple(x[3:])))
        for key in ("verified_base_pairs", "sampled_extra_pairs")
        for x in sol[key]
    }
    lifted = [f for f in faces if hit(f)]
    if not lifted or len(lifted) != len(corrected):
        raise ValueError("missing or duplicate face")
    selected.update(frozenset((tuple(f["first"]), tuple(f["second"]))) for f in lifted)
    cuts = {}
    if (folder / "cuts").exists():
        for line in (folder / "cuts").read_text().splitlines():
            i, a, b, c = map(int, line.split())
            cuts[i] = a * b * c
    report = dict(
        lifted=stats(lifted),
        all=stats(faces),
        coverage=split_coverage(faces, cuts, len(cells), selected),
    )
    print(report, flush=True)
    offsets = [0.05, 0.01, 0.001, 0.0001, 0.00001]
    x = np.concatenate(
        [np.array(list(product([t, 0.5, 1 - t], repeat=3))) for t in offsets]
    )
    peaks = []
    for i, c in enumerate(cells):
        s = sample(parents, cells, plans, i, x, mat)[2]
        dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        peaks.append(
            np.sqrt(1.5 * (dev**2).sum((1, 2))).reshape(len(offsets), -1).max(1)
        )
    report.update(
        offsets=offsets,
        peak=np.max(peaks, 0).tolist(),
        worst=np.argmax(peaks, 0).tolist(),
    )
    print(report, flush=True)
    (folder / (name + "-audit.json")).write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]), sys.argv[2])
