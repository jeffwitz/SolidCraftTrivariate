"""Fitted-only comparison on the chord-redistributed atlas."""

import json
from pathlib import Path
import numpy as np
from affine_space import integration
from check import ROOT, assess, basis, contacts, fitted, inputs, require, sensitivity
from distortion import diagnostics


def load(p):
    return json.loads(Path(p).read_text())


def volume(cells, q):
    total = 0.0
    for c in cells:
        for t, w in integration(c, q):
            det = np.linalg.det(basis(c, t)[2])
            if not np.all(det > 0):
                raise ValueError("invalid volume rule")
            total += w @ det
    return total


def main():
    original, job = inputs()
    root = ROOT / "docs/results/opening-bevel-fit"
    require(
        root / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    archive = np.load(root / "stresses.npz")
    xyz, p5 = archive["xyz"], archive["P5"]
    old = load(root / "metrics.json")
    body = load("chord/feature.json")["body"]
    for k in original.keys() - {"parents"}:
        if original[k] != body[k]:
            raise ValueError("lineage or topology changed")
    changed = [
        p["id"]
        for p, t in zip(body["parents"], original["parents"], strict=True)
        if p != t
    ]
    result = {"changed": changed}
    sig = {}
    mat = job["material"]
    for q in (6, 8):
        sol = load(f"chord/matched-rail-smooth{q}.json")
        cells = sol["sampled_cells"]
        for c, d in zip(cells, load("cells.json"), strict=True):
            if any(c[k] != d[k] for k in d):
                raise ValueError("box changed")
        tag = str(q)
        sol["volume_mm3"] = volume(cells, q)
        sol["area_mm2"] = -sol["applied_force_n"][2]
        stresses, sample = fitted(body, cells, xyz.reshape(-1, 3), mat)
        sig[tag] = stresses.reshape(p5.shape)
        traces = contacts(body, cells, sample, mat)
        item = assess("chord" + tag, sol, old["fem"][-1], xyz, sig[tag], p5, traces, [])
        item["reduction"] = sol["diagnostic"]
        result[tag] = item
        print(item, flush=True)
    result["order"] = sensitivity(
        *sig.values(), result["6"]["energy"], result["8"]["energy"]
    )
    result["witness"] = {}
    for t in ["fitted", "matched-rail-smooth8"]:
        w = old[t]["traces"]["worst"]
        result["witness"][t] = {
            k: diagnostics(b, cells, w)
            for k, b in [("before", original), ("after", body)]
        }
    result["new_worst"] = diagnostics(body, cells, traces["worst"])
    Path("chord/metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("chord/stresses.npz", **sig)


if __name__ == "__main__":
    main()
