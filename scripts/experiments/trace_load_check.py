"""One-sided residual against the actual constant traction on a complete feature."""

import json
from itertools import product
from pathlib import Path
import numpy as np
from trace_lift_check import sample


def audit(folder, name, order, *, evaluator=sample):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    body = read("feature")["body"]
    job = read("job")
    (load,) = job["loads"]
    if set(load["select"]) != {"feature"}:
        raise ValueError("requires one whole feature")
    traction = np.array(load["vector_mpa"])
    parents = {p["id"]: p for p in body["parents"]}
    sol = read(name)
    cells = sol["sampled_cells"]
    plans = {int(i): v for i, v in sol.get("face_extensions", {}).items()}
    x, w = np.polynomial.legendre.leggauss(order)
    uv = np.array(list(product((x + 1) / 2, repeat=2)))
    weights = np.outer(w, w).ravel() / 4
    seen = set()
    area = sq = 0.0
    worst = {}
    for record in body["boundary_regions"]:
        if record["feature"] != load["select"]["feature"]:
            continue
        region = record["region"]
        k, t = region["axis"], int(region["upper"])
        lo, hi = np.array([[a / b for a, b in axis] for axis in region["domain"]]).T
        total = 0.0
        for i, c in enumerate(cells):
            if c["native_parent_id"] != region["parent"]:
                continue
            p = parents[region["parent"]]
            knots = p["knots"][k]
            a, b = knots[-1 if t else 0]
            if c["domain"][k][t] != a / b:
                continue
            lower, upper = np.delete(c["domain"], k, 0).T
            if np.any((lower >= hi) | (upper <= lo)):
                continue
            if np.any((lower < lo) | (upper > hi)) or (i, k, t) in seen:
                raise ValueError("overlapping or partial cell")
            seen.add((i, k, t))
            total += np.prod(upper - lower)
            pos, _, s, j = evaluator(
                parents, cells, plans, i, np.insert(uv, k, t, axis=1), job["material"]
            )
            n = np.cross(j[:, :, (k + 1) % 3], j[:, :, (k + 2) % 3]) * (2 * t - 1)
            da = np.linalg.norm(n, axis=1)
            if np.any(da <= 0) or not np.all(np.linalg.det(j) > 0):
                raise ValueError("invalid face")
            actual = np.einsum("ijk,ik->ij", s, n / da[:, None])
            err = np.linalg.norm(actual - traction, axis=1)
            area += weights @ da
            sq += (weights * da) @ (err**2)
            m = err.argmax()
            if err[m] > worst.get("mpa", -1):
                worst = dict(
                    mpa=float(err[m]),
                    point=pos[m].tolist(),
                    traction=actual[m].tolist(),
                    cell=i,
                )
        if not np.isclose(total, np.prod(hi - lo), rtol=1e-10, atol=0):
            raise ValueError("missing boundary area")
    if not area > 0:
        raise ValueError("empty load")
    return dict(
        name=name,
        order=order,
        faces=len(seen),
        area=float(area),
        expected=traction.tolist(),
        rms_mpa=float(np.sqrt(sq / area)),
        worst=worst,
    )


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            audit(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])), allow_nan=False
        )
    )
