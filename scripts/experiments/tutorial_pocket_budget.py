"""Near-equal displacement budgets on the retained pocket, with fixed FEM data."""

from pathlib import Path
import json
import subprocess
import sys
from tutorial_pocket_maps import plot
from tutorial_pocket_section import grid, iga, fem
from tutorial_pocket_iga import traces
from native_analysis.traction_jump import measure


def solve(folder):
    job = json.loads((folder / "job.json").read_text())
    job["plan"]["max_cells"] = 8192
    inputs = folder / "budget-job.json"
    inputs.write_text(json.dumps(job))
    subprocess.run(
        [
            sys.executable,
            "scripts/solve_native.py",
            "--model",
            folder / "feature.json",
            "--job",
            inputs,
            "--engine",
            "rust",
            "--field",
            "certified-polynomial-q2-c0",
            "--auto-continuity",
            "--subdivisions",
            "7",
            "--rust-polynomial",
            "target/release/examples/solve_polynomial_native",
            "--output",
            folder / "budget",
        ],
        check=True,
    )


def report(folder):
    def read(name):
        return json.loads((folder / name).read_text())

    ref = read("h2.json")
    r = read("budget/result.json")
    body = read("feature.json")["body"]
    material = read("job.json")["material"]
    data = measure(body, r, material)
    data.pop("faces")
    data["probe_mpa"] = [v for _, v in traces(body, r, material)]
    for key in (
        "analysis_subdivisions",
        "cells",
        "parents",
        "free_dofs",
        "c1_faces",
        "c0_only_faces",
        "c1_interparent_faces",
        "relative_residual",
        "strain_energy_n_mm",
        "applied_force_n",
    ):
        data[key] = r[key]
    data["budget_delta"] = r["free_dofs"] / ref["free_dofs"] - 1
    data["passed"] = bool(
        abs(data["budget_delta"]) <= 0.05
        and data["relative_residual"] < 1e-8
        and data["max_u_jump_mm"] < 1e-10
    )
    print(json.dumps(data), flush=True)
    if not data["passed"]:
        raise ValueError("Check the recorded budget and residuals")


def maps(folder, output):
    y, _, points = grid()
    a = iga(folder, points).reshape(y.shape)
    b = iga(folder, points, "budget/result.json").reshape(y.shape)
    c = fem(folder, points).reshape(y.shape)
    plot(a, b, c, output, automatic="IGA n = 7  ·  automatic C¹")


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    solve(folder)
    report(folder)
    maps(folder, sys.argv[2])
