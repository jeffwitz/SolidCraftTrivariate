"""Independent interior samples approaching the extended faces."""

import json, sys
from itertools import product
from pathlib import Path
import numpy as np
from trace_lift_check import sample
from trace_jets import face_pairs


def scan(folder, name):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    body = read("feature")["body"]
    sol = read(name)
    cells = sol["sampled_cells"]
    plans = {int(k): v for k, v in sol["face_extensions"].items()}
    mat = read("job")["material"]
    parents = {p["id"]: p for p in body["parents"]}
    corrected = {(i, f[0], f[1]) for i, v in plans.items() for f in v}
    offsets = [0.01, 0.001, 0.0001, 0.00001, 0.000001]
    grid = np.array(list(product([0.1, 0.37, 0.69, 0.9], repeat=2)))

    def side(f, uv):
        i, k, s = f
        x = np.vstack([np.insert(uv, k, s + (1 - 2 * s) * e, axis=1) for e in offsets])
        stress = sample(parents, cells, plans, i, x, mat)[2]
        dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        return np.sqrt(1.5 * (dev**2).sum((1, 2))).reshape(len(offsets), -1)

    diff = []
    peaks = []
    for a, b, o, _ in face_pairs(body, cells):
        if a not in corrected and b not in corrected:
            continue
        uv = grid.copy()
        for k, key in enumerate(["flip_first", "flip_second"]):
            if o.get(key):
                uv[:, k] = 1 - uv[:, k]
        x = side(a, grid)
        y = side(b, uv[:, ::-1] if o.get("swap") else uv)
        diff.append(np.max(abs(x - y), axis=1))
        peaks.append(np.maximum(x, y).max(axis=1))
    result = dict(
        offsets=offsets,
        count=len(diff),
        max_jump=np.max(diff, axis=0).tolist(),
        max_mpa=np.max(peaks, axis=0).tolist(),
    )
    print(result)
    (folder / (name + "-offsets.json")).write_text(
        json.dumps(result, allow_nan=False, indent=2)
    )


if __name__ == "__main__":
    scan(Path(sys.argv[1]), sys.argv[2])
