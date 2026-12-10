"""Regressions against affine elasticity and independent rational evaluation."""

import argparse
import itertools
import json
import random
import subprocess
from pathlib import Path

import numpy as np
from common_job import prepare
from export_mesh import export
from native_cells import as_manifest


def affine_case(index, *, include_native=False):
    rng = random.Random(524400 + index)
    count = 1 + index % 2
    dims = np.array([2 * rng.randrange(1, 8) for _ in range(3)])
    origin = np.array([rng.randrange(-40, 40) for _ in range(3)])
    perm = rng.sample(range(3), 3)
    rotation = np.eye(3, dtype=int)[:, perm]
    rotation *= [rng.choice((-1, 1)) for _ in range(3)]
    if np.linalg.det(rotation) < 0:
        rotation[:, 0] *= -1
    parents, regions = [], []

    def side(n, axis, upper):
        return {
            "parent": n,
            "axis": axis,
            "upper": upper,
            "domain": [[[0, 1], [1, 1]]] * 2,
        }

    for p in range(count):
        name = f"chart-{p}"
        controls = []
        gauge = 1 if p == 0 else rng.randrange(2, 7)
        for u, v, w in itertools.product(range(3), repeat=3):
            grid = (u + 2 * p, v, w) if p == 0 else (u + 2 * p, 2 - w, v)
            coord = origin + rotation @ (dims * np.array(grid) // 2)
            controls.append([*(gauge * coord).tolist(), gauge])
        parents.append(
            {
                "id": name,
                "shape": [3] * 3,
                "degrees": [2] * 3,
                "knots": [[[0, 1]] * 3 + [[1, 1]] * 3] * 3,
                "controls": controls,
            }
        )
        for axis, upper in itertools.product(range(3), (False, True)):
            if axis == 0 and count == 2 and upper == (p == 0):
                continue
            regions.append({"region": side(name, axis, upper)})
    links = (
        [
            {
                "first": side("chart-0", 0, True),
                "second": side("chart-1", 0, False),
                "orientation": {"swap": True, "flip_first": True, "flip_second": False},
            }
        ]
        if count == 2
        else []
    )
    body = {
        "schema": "native_nurbs_body_v1",
        "parents": parents,
        "interfaces": links,
        "boundary_regions": regions,
    }
    geom_map = {
        "parents": [
            {"native_parent_id": p["id"], "gismo_id": i} for i, p in enumerate(parents)
        ]
    }
    manifest = as_manifest(body, geom_map)
    E = rng.randrange(50, 300) * 1000
    traction = rng.randrange(1, 25) / 4
    job = {
        "schema": "solidcraft_mechanical_job_v1",
        "formulation": "displacement",
        "material": {"young_mpa": E, "poisson": 0},
        "order": 4,
    }
    load = traction * rotation[:, 0]
    resolved = {
        "supports": [{"patch": 0, "side": "u0", "components": [0, 1, 2]}],
        "loads": [{"patch": count - 1, "side": "u1", "vector_mpa": load.tolist()}],
    }
    reference = []
    for p in parents:
        xyz = np.array(p["controls"])
        distance = (xyz[:, :3] / xyz[:, 3, None] - origin) @ rotation[:, 0]
        reference.append(distance[:, None] * load / E)
    volume = int(count * np.prod(dims))
    energy = volume * traction**2 / (2 * E)
    case = (
        manifest,
        job,
        resolved,
        np.array(reference),
        energy,
        volume,
        load * dims[1] * dims[2],
    )
    return (case, body, geom_map) if include_native else case


def map_errors(result, cells):
    position = derivative = 0.0
    for sample in result["map_samples"]:
        h = np.array(cells[sample["patch"]]["controls_homogeneous"], float).reshape(
            3, 3, 3, 4
        )
        b = np.array([[(1 - t) ** 2, 2 * t * (1 - t), t * t] for t in sample["uvw"]])
        db = np.array([[-2 * (1 - t), 2 - 4 * t, 2 * t] for t in sample["uvw"]])

        def val(basis):
            return np.einsum("i,j,k,ijkl->l", *basis, h)

        p = val(b)
        x = p[:3] / p[3]
        jac = []
        for d in range(3):
            q = b.copy()
            q[d] = db[d]
            a = val(q)
            jac.append((a[:3] - x * a[3]) / p[3])
        position = max(
            position, np.linalg.norm(sample["xyz"] - x) / max(1.0, np.linalg.norm(x))
        )
        derivative = max(
            derivative,
            np.linalg.norm(sample["jacobian_columns"] - np.array(jac))
            / np.linalg.norm(jac),
        )
    return position, derivative


def check_affine(exe, directory):
    maximum = {}
    for i in range(50):
        manifest, job, resolved, ref, energy, volume, load = affine_case(i)
        mesh, attrs = export(manifest)
        (directory / "trial.mesh").write_text(mesh)
        (directory / "trial.params").write_text(prepare(job, resolved, attrs))
        subprocess.run(
            [
                exe,
                directory / "trial.mesh",
                directory / "trial.params",
                directory / "trial.json",
            ],
            check=True,
        )
        result = json.loads((directory / "trial.json").read_text())
        u = np.array(result["patch_displacements_mm"])
        position, jac = map_errors(result, manifest["cells"])
        errors = {
            "displacement": np.linalg.norm(u - ref) / np.linalg.norm(ref),
            "energy": abs(result["strain_energy_n_mm"] / energy - 1),
            "volume": abs(result["volume_mm3"] / volume - 1),
            "applied": np.linalg.norm(result["applied_force_n"] - load)
            / np.linalg.norm(load),
            "reaction": np.linalg.norm(result["reaction_force_n"] + load)
            / np.linalg.norm(load),
            "residual": result["relative_residual"],
            "position": position,
            "jacobian": jac,
        }
        for k, v in errors.items():
            maximum[k] = max(maximum.get(k, 0), v)
            if not v <= (1e-10 if k in ("position", "jacobian") else 1e-8):
                raise ValueError(f"{i}: {k}={v}")
    return {"passed": 50, "maximum": maximum}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("directory", type=Path)
    a = parser.parse_args()
    a.directory.mkdir(parents=True, exist_ok=True)
    print(json.dumps(check_affine(a.solver.resolve(), a.directory), indent=2))
