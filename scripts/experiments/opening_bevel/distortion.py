"""Post-solve local diagnostic only; not a certificate or marking input."""

from pathlib import Path
import json
from itertools import product
import numpy as np
from affine_space import prepare, basis
from run import inputs


def diagnostics(body, cells, worst):
    p = {x["id"]: x for x in body["parents"]}
    target = np.array(worst["xyz"])
    t = (np.polynomial.legendre.leggauss(4)[0] + 1) / 2
    output = []
    for i, k, s in worst["faces"]:
        c = cells[i].copy()
        prepare(p[c["native_parent_id"]], c)
        v, _, jac = basis(
            c, np.insert(np.array(list(product(t, repeat=2))), k, s, axis=1)
        )
        x = v @ c["field_xyz"]
        j = np.linalg.norm(x - target, axis=1).argmin()
        if np.linalg.norm(x[j] - target) > 1e-7:
            raise ValueError("unmatched diagnostic point")
        a = jac[j]
        d = np.linalg.norm(a, axis=0)
        output.append(
            dict(
                parent=c["native_parent_id"],
                cell=i,
                axis=k,
                normalized_det=np.linalg.det(a) / np.prod(d),
                singular_values=np.linalg.svd(a, compute_uv=False).tolist(),
                condition=np.linalg.cond(a),
                column_lengths=d.tolist(),
            )
        )
    return output


if __name__ == "__main__":
    body, _ = inputs()
    r = json.loads(Path("metrics.json").read_text())
    c = json.loads(Path("fitted.json").read_text())["sampled_cells"]
    data = {
        t: diagnostics(body, c, r[t]["traces"]["worst"])
        for t in ("fitted", "matched-rail-smooth6", "matched-rail-smooth8")
    }
    Path("distortion.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
