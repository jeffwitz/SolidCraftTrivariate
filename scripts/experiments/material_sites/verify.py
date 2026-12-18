"""One-sided trace consistency and held-out P5 comparison."""

import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from run import require, ROOT
from sites import domain
from material_solve import Field
from check import assess, basis, contacts, sensitivity
from readback import von_mises


def physical(field, x, u, mat):
    rot = field.f["rot"]
    p = (x - field.f["o"]) @ rot
    vals = []
    for i in range(0, len(p), 4096):
        pts = p[i : i + 4096]
        _, ids, starts, g = field.block(pts)
        vals.append(
            np.stack(
                [
                    csr_matrix((a, ids, starts), shape=(len(pts), field.n)) @ u
                    for a in g.T
                ],
                2,
            )
        )
    v = np.concatenate(vals)
    grad = rot @ v[:, :, 1:] @ rot.T
    nu = mat["poisson"]
    mu = mat["young_mpa"] / (2 * (1 + nu))
    lam = 2 * mu * nu / (1 - 2 * nu)
    stress = mu * (grad + grad.transpose(0, 2, 1)) + lam * np.einsum(
        "nii,jk->njk", grad, np.eye(3)
    )
    return v[:, :, 0] @ rot.T, stress


def check(field, q, body, cells, mat, ref, xyz, p5):
    u = np.load(f"u{q}.npy")

    def sample(c, t, m):
        v, _, j = basis(c, t)
        x = v @ c["field_xyz"]
        return x, *physical(field, x, u, m), j

    traces = contacts(body, cells, sample, mat)
    sigma = physical(field, xyz.reshape(-1, 3), u, mat)[1].reshape(p5.shape)
    record = assess(
        f"mls{q}",
        json.loads(Path(f"sol{q}.json").read_text()),
        ref,
        xyz,
        sigma,
        p5,
        traces,
        [],
    )
    for row, (i, j) in zip(record["profiles"], np.ndindex(2, 2)):
        a, b = von_mises(sigma[i, j]), von_mises(p5[i, j])
        np.testing.assert_allclose(
            [row["vm"], row["error"], row["motion"]],
            [
                np.linalg.norm(a - b) / np.linalg.norm(b),
                abs(a.max() / b.max() - 1),
                np.linalg.norm(xyz[i, j, a.argmax()] - xyz[i, j, b.argmax()]),
            ],
            atol=1e-10,
        )
    print(record, flush=True)
    return record, sigma


def main():
    body, cells, job, _ = domain()
    field = Field(dict(np.load("sites.npz")))
    outputs = ROOT / "docs/results/opening-bevel-fit"
    require(
        outputs / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    f = np.load(outputs / "stresses.npz")
    xyz, p5 = f["xyz"], f["P5"]
    ref = json.loads((outputs / "metrics.json").read_text())["fem"][-1]
    result = {}
    stresses = {}
    for q in (4, 6):
        result[str(q)], stresses[str(q)] = check(
            field, q, body, cells, job["material"], ref, xyz, p5
        )
    result["order"] = sensitivity(
        *stresses.values(), result["4"]["energy"], result["6"]["energy"]
    )
    Path("metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("stresses.npz", **stresses)


if __name__ == "__main__":
    main()
