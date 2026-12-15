"""Probe the interior on the local metric length, including thin layers."""

import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
from trace_lift import decay
from trace_lift_check import sample


def scan(folder, name):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    sol = read(name)
    cells = sol["sampled_cells"]
    plans = {int(i): v for i, v in sol["face_extensions"].items()}
    mat = read("job")["material"]
    parents = {p["id"]: p for p in read("feature")["body"]["parents"]}
    distances = [0.2, 0.02, 0.002, 0.0002, 0.00002]
    uv = np.vstack(
        [np.array(list(product([t, 0.5, 1 - t], repeat=2))) for t in distances]
    )
    peaks = []
    for i, faces in plans.items():
        for f in faces:
            k, s = f[:2]
            length = 1 / np.sqrt(decay(parents, cells, i, f, uv))
            x = np.vstack(
                [
                    np.insert(uv, k, s + (1 - 2 * s) * a * length, axis=1)
                    for a in [0.25, 1, 2]
                ]
            )
            stress = sample(parents, cells, plans, i, x, mat)[2]
            dev = (
                stress
                - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
            )
            vm = np.sqrt(1.5 * (dev**2).sum((1, 2))).reshape(3, len(distances), 9)
            peaks.append((i, k, s, vm.max((0, 2))))
    values = np.stack([r[-1] for r in peaks])
    result = dict(
        edge_distances=distances,
        peak_mpa=values.max(0).tolist(),
        faces=[peaks[i][:3] for i in values.argmax(0)],
    )
    print(result)
    (folder / (name + "-layer.json")).write_text(
        json.dumps(result, indent=2, allow_nan=False)
    )


if __name__ == "__main__":
    scan(Path(sys.argv[1]), sys.argv[2])
