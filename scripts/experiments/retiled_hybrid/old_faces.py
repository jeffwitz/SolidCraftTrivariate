"""Post-hoc control: same incidences before retiling, not same physical points."""

import json
import re
import sys
from pathlib import Path

import numpy as np
from affine_space import evaluate_field, face_pairs, grid, orient
from atlas import load
from run import INPUT, ROOT, require


def compare(path, q, links):
    body = json.loads(require(path / "feature.json", INPUT))["body"]
    job = load("job.json")
    mat = job["material"]
    sol = load(path / f"matched-rail-smooth{q}.json")
    cells = sol["sampled_cells"]
    archive = load(ROOT / "docs/results/opening-bevel-fit/metrics.json")[
        f"matched-rail-smooth{q}"
    ]
    np.testing.assert_allclose(
        sol["strain_energy_n_mm"], archive["energy"], rtol=1.0e-10
    )
    rows = load("fit/metrics.json")[str(q)]["moved"]
    x = grid(*[(np.polynomial.legendre.leggauss(4)[0] + 1) / 2] * 2)
    result = {
        name: dict(old=0.0, new=row["max_jump"], count=0) for name, row in rows.items()
    }
    for a, b, o, inter in face_pairs(body, cells):
        if not inter:
            continue
        names = frozenset(cells[i]["native_parent_id"] for i, k, s in [a, b])
        if names not in links:
            continue
        row = result[links[names]]
        v, u = [
            evaluate_field(
                cells[i], np.insert(uv, k, s, axis=1), mat, stresses=True, trace=True
            )
            for (i, k, s), uv in [(a, x), (b, orient(x, o))]
        ]
        if not np.linalg.norm(v[0] - u[0], axis=1).max() < 1.0e-7:
            raise ValueError("old contact mismatch")
        row["old"] = max(row["old"], np.linalg.norm(v[2] - u[2], axis=(1, 2)).max())
        row["count"] += 1
    if any(v["count"] != rows[k]["fragments"] for k, v in result.items()):
        raise ValueError("face count changed")
    return result


if __name__ == "__main__":
    links = {
        frozenset([a, b]): a
        for a, b in re.findall(
            r'low: "([^"]+)", high: "([^"]+)"', Path("splices.log").read_text()
        )
    }
    data = {q: compare(Path(sys.argv[1]), q, links) for q in (6, 8)}
    Path("before.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(data[8])
