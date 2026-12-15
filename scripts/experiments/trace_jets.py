"""Experimental floating physical jet rows on certified Rust cells."""

import json, sys
from itertools import product
from pathlib import Path
import numpy as np
from network_field import correction

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from native_analysis.traction_jump import face_pairs
from native_analysis.sample_nodal_fields import evaluate


def basis(c, x):
    # All local nodal gradients in parameter coordinates.
    v = [
        np.stack([(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)], 1)
        for t in x.T
    ]
    dv = [np.stack([4 * t - 3, 4 - 8 * t, 4 * t - 1], 1) for t in x.T]

    def tensor(f):
        return np.einsum("ni,nj,nk->nijk", *f).reshape(len(x), 27)

    w = np.array(c["field_weights"])
    a = tensor(v) * w
    d = np.stack([tensor(v[:i] + [dv[i]] + v[i + 1 :]) * w for i in range(3)], -1)
    den = a.sum(1, keepdims=True)
    d = (d - (a / den)[:, :, None] * d.sum(1, keepdims=True)) / den[:, :, None]
    if "rail_coefficients" in c:
        _, lift = correction(dict(c, u_mm=np.eye(27)), c["rail_coefficients"], x)
        d += lift
    return d


def equations(parents, cells, pair, uv, heights=None):
    a, b, o, _ = pair
    q = uv.copy()
    for i, k in enumerate(("flip_first", "flip_second")):
        if o.get(k):
            q[:, i] = 1 - q[:, i]
    if o.get("swap"):
        q = q[:, ::-1]
    normal = None
    cols = []
    vals = []
    for (i, k, side), z in [(a, uv), (b, q)]:
        c = cells[i]
        x = np.insert(z, k, side, axis=1)
        p = parents[c["native_parent_id"]]
        xyz, _, _, jac = evaluate(
            p,
            c,
            x,
            dict(young_mpa=1, poisson=0),
            point_cloud=True,
            stresses=True,
            trace=True,
        )
        if normal is None:
            normal = np.cross(jac[:, :, (k + 1) % 3], jac[:, :, (k + 2) % 3])
            ref = xyz
        else:
            np.testing.assert_allclose(
                xyz, ref, rtol=0, atol=512 * np.finfo(float).eps * np.max(abs(ref))
            )
        if heights is not None:
            # The central Gauss site is invariant under both flips and swaps.
            mid = np.flatnonzero(np.all(z == 0.5, axis=1)).item()
            heights.append(1 / np.linalg.norm(np.linalg.inv(jac[mid])[k]))
        v = np.linalg.solve(jac, normal[:, :, None])
        cols.extend(c["scalar_dofs"])
        vals.append((basis(c, x) @ v)[:, :, 0])
    ids, inv = np.unique(cols, return_inverse=True)
    m = np.zeros((len(z), len(ids)))
    np.add.at(m.T, inv, np.column_stack([vals[0], -vals[1]]).T)
    return ids, m / np.linalg.norm(m, axis=1)[:, None]


def read(folder):
    data = json.loads((folder / "raw.json").read_bytes())
    for c in data["sampled_cells"]:
        c["field_weights"] = c.pop("probe_weights")
    for line in data.get("experimental_rail_rows", "").splitlines():
        i, *r = line.split()
        data["sampled_cells"][int(i)]["rail_coefficients"] = list(map(float, r))
    return data


def prepare(folder, body):
    data = read(folder)
    cells = data["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    pairs = list(face_pairs(body, cells))
    grid = np.array(
        list(product((np.polynomial.legendre.leggauss(7)[0] + 1) / 2, repeat=2))
    )
    test = np.random.default_rng(4137).uniform(0.001, 0.999, (23, 2))
    names = []
    ids = []
    rows = []
    hold = []
    ratios = []
    for pair in pairs:
        heights = []
        idx, m = equations(parents, cells, pair, np.vstack([grid, test]), heights)
        ratios.append(max(heights) / min(heights))
        names.append([*pair[0], *pair[1]])
        ids.append(idx)
        rows.append(m[: len(grid)])
        hold.append(m[len(grid) :])
    np.savez(
        folder / "equations.npz",
        pairs=names,
        ids=ids,
        rows=rows,
        hold=hold,
        ratios=ratios,
    )


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_bytes())["body"])
