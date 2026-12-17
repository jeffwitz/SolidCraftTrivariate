"""Reproduce the two-bar control and independent component solves."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

import numpy as np
from mixed_moments import ARCHIVE
from mixed_physical import extract, grids, integrate, solve
from mixed_separated import prepare, solve_components, sample
from test_mixed_separated import patch, generate


def compare(model, job, local):
    grid = grids(model, 9, local)
    shared = solve(grid, integrate(model, grid), job)
    system = prepare(model, grid)
    split, u = solve_components(system, job)
    indices = list(range(len(model["sections"]))) + list(
        range(-1, -1 - len(model["caps"]), -1)
    )
    probe = sample(
        system, u, job["material"], indices, [[0.5, 0.5, 0.5]] * len(indices)
    )
    if not all(np.isfinite(v).all() for v in probe):
        raise ValueError("nonfinite probe")
    reaction = np.array(split["reaction_force_n"])
    load = np.array(split["applied_force_n"])
    np.testing.assert_allclose(load, shared["applied_force_n"], rtol=1.0e-10, atol=0.0)

    def controls(r):
        return {
            k: r[k] for k in ("free_dofs", "strain_energy_n_mm", "relative_residual")
        }

    return dict(
        shared=controls(shared),
        separated=controls(split),
        imbalance=float(np.linalg.norm(reaction + load) / np.linalg.norm(load)),
        probes=len(indices),
        **{
            k: split[k]
            for k in (
                "moment_defect",
                "load_defect",
                "extensions",
                "clamp_pairs",
                "scalar_copies",
            )
        },
    )


def run(kernel, folder):
    with zipfile.ZipFile(ARCHIVE) as z:
        doc = json.loads(z.read("feature.json"))
        job = json.loads(z.read("job.json"))
    doc.pop("body", None)
    output = dict(archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())
    for name in ("rounded", "plain"):
        src = folder / "input.json"
        src.write_text(json.dumps(doc))
        model = extract(kernel, src, "partial")
        case = {}
        for label in ("uniform", "local"):
            try:
                case[label] = compare(model, job, label == "local")
            except ValueError as exc:
                case[label] = dict(refusal=str(exc))
        output[name] = case
        doc["edits"].pop()
    output["bars"] = {
        f"{n}-{kind}": patch(n, kind == "local", negative=(n, kind) == (4, "uniform"))
        for n in (4, 5)
        for kind in ("uniform", "local")
    }
    for label, seed, count in [
        ("development", 0xC36A2609, 50),
        ("held_out", 0x150AED8F, 10),
    ]:
        results = list(generate(seed, count))
        output[label] = dict(
            count=len(results),
            **{
                key: max(r[key] for r in results)
                for key in ("relative_energy", "cardinal_defect")
            },
        )
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--kernel", type=Path, required=True)
    with tempfile.TemporaryDirectory() as folder:
        result = run(p.parse_args().kernel, Path(folder))
    print(json.dumps(result, indent=2, allow_nan=False))
    if "refusal" in str(result):
        raise SystemExit(1)
