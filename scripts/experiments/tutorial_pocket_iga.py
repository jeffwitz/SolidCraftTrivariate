"""Reproduce the two fixed diagnostic protocols from the retained native example."""

import json
from itertools import product
from pathlib import Path
import subprocess
import sys
import numpy as np
from native_analysis.sample_nodal_fields import evaluate
from native_analysis.traction_jump import measure


def traces(body, result, material):
    parents = {p["id"]: p for p in body["parents"]}
    q = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
    samples = []
    for c in result["sampled_cells"]:
        p = parents[c["native_parent_id"]]
        xyz, _ = evaluate(p, c, q, material, stresses=False, point_cloud=True)
        for t in q[np.linalg.norm(xyz - [4, 3, 2.7], axis=1) < 1e-10]:
            _, _, vm = evaluate(
                p, c, t[None], material, stresses=True, point_cloud=True
            )
            samples.append([p["id"], float(vm[0])])
    if len(set(s[0] for s in samples)) != 2:
        raise ValueError("Expected the two traces at the retained interface")
    return samples


def report(folder):
    feature = folder / "feature.json"
    job = folder / "job.json"
    body = json.loads(feature.read_text())["body"]
    material = json.loads(job.read_text())["material"]
    for h in range(3):
        path = folder / f"h{h}.json"
        subprocess.run(
            [
                "target/release/examples/solve_polynomial_native",
                feature,
                job,
                path,
                "--certified",
                "auto",
                "--h-level",
                str(h),
            ],
            check=True,
        )
        result = json.loads(path.read_text())
        data = {
            k: result[k]
            for k in (
                "free_dofs",
                "strain_energy_n_mm",
                "relative_residual",
                "applied_force_n",
            )
        }
        data["mean_z"] = -result["compliance_n_mm"] / abs(result["applied_force_n"][2])
        data["probe_mpa"] = traces(body, result, material)
        for n in (4, 8):
            sample = measure(body, result, material, n)
            sample["count"] = len(sample.pop("faces"))
            data[f"q{n}"] = sample
        print(json.dumps(data), flush=True)


if __name__ == "__main__":
    report(Path(sys.argv[1]))
