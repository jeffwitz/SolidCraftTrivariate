"""Build and compare homologous rational Q2 fields from three solve_native runs."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np


def read(path):
    return json.loads(path.read_bytes())


def compare_mfem_stresses(mfem, rust, cells):
    """Compare actual MFEM tensor evaluations to the Rust solution at the same parameters."""
    blocks = {b["id"]: b for b in rust["analysis_blocks"]}
    free_field = np.asarray(rust["displacement_mm_xyz"]).reshape(-1, 3)
    material = rust["job"]["material"]
    young, nu = material["young_mpa"], material["poisson"]
    mu = young / (2 * (1 + nu))
    reference, computed = [], []
    for sample in mfem["map_samples"]:
        block = blocks[cells[sample["patch"]]["id"]]
        h = np.asarray(block["controls"], dtype=float)
        t = np.asarray(sample["uvw"])
        basis = np.stack(((1-t)**2, 2*t*(1-t), t*t), axis=1)
        derivative = np.stack((-2*(1-t), 2-4*t, 2*t), axis=1)
        def tensor(axis=None):
            rows = basis.copy()
            if axis is not None:
                rows[axis] = derivative[axis]
            return np.einsum("i,j,k->ijk", *rows).reshape(-1)
        w = h[:, 3]
        weight = tensor() @ w
        r = tensor() * w / weight
        dr = np.stack([(tensor(a)*w - r*(tensor(a)@w))/weight for a in range(3)])
        jacobian = dr @ (h[:, :3]/w[:, None])
        gradient = np.linalg.solve(jacobian, dr @ free_field[block["dofs"]])
        strain = (gradient + gradient.T)/2
        sigma = 2*mu*(strain + nu/(1-2*nu)*np.trace(strain)*np.eye(3))
        computed.extend([*np.diag(sigma), *(np.sqrt(2)*sigma[[1,0,0],[2,2,1]])])
        reference.extend(sample["stress_mandel_mpa"])
    return np.linalg.norm(np.asarray(computed)-reference)/np.linalg.norm(reference)


def audit(root, q, cli, scripts):
    rust = root / f"rust-q{q}" / "result.json"
    reference = root / f"gismo-q{q}"
    body = read(reference / "analysis-body.json")
    mapping = read(reference / "geometry-map.json")
    cells = {p["id"]: p for p in body["parents"]}
    manifest = root / f"field-map-q{q}.json"
    manifest.write_text(json.dumps({"cells": [
        {"id": p["native_parent_id"], "controls_homogeneous": cells[p["native_parent_id"]]["controls"]}
        for p in sorted(mapping["parents"], key=lambda row: row["gismo_id"])
    ]}))
    for engine in ("gismo", "mfem"):
        run = root / f"{engine}-q{q}"
        for name in ("analysis-body.json", "geometry-map.json", "boundary-map.json", "resolved-job.json"):
            if read(run / name) != read(reference / name):
                raise ValueError(f"{engine}: inconsistent {name}")
        fields = run / "fields"
        subprocess.run([sys.executable, scripts / "export_compared_fields.py",
                        "--cli", cli, "--subdivisions", "2", rust, run / "result.json",
                        manifest, fields], check=True)
        args = [sys.executable, scripts / "check_pair_fields.py", rust, run / "result.json",
                run / "geometry-map.json", run / "geometry.xml", fields]
        checked = json.loads(subprocess.check_output(args))
        stress = []
        for name in ("rust", "external-minus-rust"):
            parts = ET.parse(fields / (name + ".vtu")).findall(".//DataArray[@Name='stress_mpa']")
            stress.append(np.concatenate([np.fromstring(p.text, sep=" ") for p in parts]))
        checked["sampled_relative_stress_tensor_l2"] = np.linalg.norm(stress[1]) / np.linalg.norm(stress[0])
        if engine == "mfem":
            checked["relative_interior_mandel_stress_vs_mfem"] = compare_mfem_stresses(
                read(run / "result.json"), read(rust), read(manifest)["cells"])
        (run / "field-audit.json").write_text(json.dumps(checked, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("--cli", default="solidcraft-trivariate")
    args = parser.parse_args()
    scripts = Path(__file__).resolve().parents[3] / "scripts/native_analysis"
    for order in (8, 16):
        audit(args.runs, order, args.cli, scripts)
