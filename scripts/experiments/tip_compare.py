"""Compare the same topological face pairs on two derived analyses."""

import json
from pathlib import Path
import numpy as np
from affine_space import basis, evaluate_field, rule
from native_analysis.traction_jump import measure


def compare(original, trial, name, order=5):
    def read(path):
        return json.loads(path.read_bytes())

    ref = read(original / "feature.json")["body"]
    body = read(trial / "feature.json")["body"]
    previous = {p["id"]: p for p in ref["parents"]}
    changed = {p["id"] for p in body["parents"] if p != previous[p["id"]]}
    if read(original / "job.json") != read(trial / "job.json"):
        raise ValueError("different jobs")
    mat = read(trial / "job.json")["material"]

    def field(p, c, x, material, **kwargs):
        return evaluate_field(c, x, material, stresses=True, trace=True)

    records = []
    for folder, atlas in ((original, ref), (trial, body)):
        sol = read(folder / (name + ".json"))
        cells = sol["sampled_cells"]
        report = measure(atlas, sol, mat, order=order, evaluator=field)
        rows = report.pop("faces")
        report["worst"] = max(rows, key=lambda a: a["vm_jump_mpa"])
        pairs = {}
        for item in rows:
            i, j = item["first"][0], item["second"][0]
            a, b = [cells[idx]["native_parent_id"] for idx in (i, j)]
            if a != b and a in changed and b in changed:
                pairs[f"{i}-{j}"] = item["vm_jump_mpa"]
        coords, weights = rule(12, 3)
        volume = sum(
            float(weights @ np.linalg.det(basis(c, coords)[2]))
            for c in cells
            if c["native_parent_id"] in changed
        )
        records.append(dict(jumps_mpa=pairs, volume_mm3=volume, **report))
    return records


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("name")
    parser.add_argument("--order", type=int, default=5)
    print(json.dumps(compare(**vars(parser.parse_args())), indent=2))
