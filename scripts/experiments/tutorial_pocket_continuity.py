"""Reproduce the pocket selective-continuity check after tutorial_pocket_iga.py."""

from pathlib import Path
import json
import subprocess
import sys
from tutorial_pocket_iga import traces
from native_analysis.traction_jump import measure


def compare(folder, h):
    def read(name):
        return json.loads((folder / name).read_text())

    output = folder / f"selective-{h}"
    subprocess.run(
        [
            sys.executable,
            "scripts/solve_native.py",
            "--model",
            folder / "feature.json",
            "--job",
            folder / "job.json",
            "--engine",
            "rust",
            "--field",
            "certified-polynomial-q2-c0",
            "--auto-continuity",
            "--h-level",
            str(h),
            "--rust-polynomial",
            "target/release/examples/solve_polynomial_native",
            "--output",
            output,
        ],
        check=True,
    )
    result = json.loads((output / "result.json").read_text())
    reference = read(f"h{h}.json")
    body = read("feature.json")["body"]
    material = read("job.json")["material"]
    data = measure(body, result, material)
    faces = {
        tuple(sorted((tuple(row["first"]), tuple(row["second"])))): row
        for row in data.pop("faces")
    }
    upgraded = [
        faces[tuple(sorted((tuple(pair[:3]), tuple(pair[3:]))))]
        for pair in result["c1_cell_pairs"]
    ]
    if (
        len(upgraded) != result["c1_faces"]
        or len(faces) != len(upgraded) + result["c0_only_faces"]
    ):
        raise ValueError("Inconsistent face classification")
    data["max_c1_rms_mpa"] = max((row["rms_mpa"] for row in upgraded), default=None)
    data["probe_mpa"] = [v for _, v in traces(body, result, material)]
    for key in (
        "c1_faces",
        "c1_interparent_faces",
        "c0_only_faces",
        "independent_scalar_dofs",
        "free_dofs",
        "relative_residual",
        "strain_energy_n_mm",
    ):
        data[key] = result[key]
    data["h"] = h
    data["passed"] = bool(
        data["strain_energy_n_mm"] <= reference["strain_energy_n_mm"] * (1 + 1e-8)
        and data["relative_residual"] < 1e-8
        and data["max_u_jump_mm"] < 1e-10
    )
    return data


if __name__ == "__main__":
    for h in range(3):
        data = compare(Path(sys.argv[1]), h)
        print(json.dumps(data), flush=True)
        if not data["passed"]:
            raise SystemExit("Failed selective continuity check")
