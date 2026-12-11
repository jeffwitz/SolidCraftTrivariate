"""Exercise the unpacked Linux companion independently of the source checkout."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import zipfile


def check(kit, reference, output):
    output.mkdir(parents=True, exist_ok=False)
    kit = kit.resolve()
    (package,) = kit.glob("solidcraft-trivariate-*.zip")
    profile = output.resolve() / "profile"
    launch = [
        sys.executable,
        kit / "scripts/solidcraft_compact_desktop.py",
        package,
        "--profile",
        profile,
        "--new-document",
    ]
    env = {
        k: v
        for k, v in os.environ.items()
        if k
        not in ("PYTHONPATH", "SOLIDCRAFT_RUST_POLYNOMIAL", "SOLIDCRAFT_TRIVARIATE_CLI")
    }
    env["PYTHONNOUSERSITE"] = "1"
    subprocess.run(
        [*launch, "--prepare-only", "--external-consumer"],
        env=env,
        cwd=output,
        check=True,
    )
    with zipfile.ZipFile(reference) as archive:
        model = archive.read("fillet/feature.json")
        job = json.loads(archive.read("job-q16.json"))
        expected = json.loads(archive.read("fillet-auto-16/scipy.json"))
    companion = profile / "companion"
    uuid = json.loads(model)["uuid"]
    revision = hashlib.sha256(model).hexdigest()
    (companion / f"native-{uuid}-{revision}.json").write_bytes(model)
    request = {
        "uuid": uuid,
        "revision": "sha256:" + revision,
        "study_id": "kit-reception",
        "engine": "rust",
        "field": "certified-polynomial-q2-c0",
        "job": job,
    }
    (companion / "simulation-request.json").write_text(json.dumps(request))
    subprocess.run([*launch, "--process-once"], env=env, cwd=output, check=True)
    outcome = json.loads((companion / "simulation-status.json").read_bytes())
    if (
        outcome["state"] != "complete"
        or outcome["revision"] != request["revision"]
        or outcome["body_digest"] != json.loads(model)["body_digest"]
        or outcome["free_dofs"] != expected["free_vector_dofs"]
        or not math.isclose(
            outcome["energy_n_mm"], expected["energy_n_mm"], rel_tol=1e-10
        )
    ):
        raise ValueError(f"Unqualified kit response: {outcome}")
    commands = json.loads(
        (Path(outcome["folder"]) / "solution/commands.json").read_bytes()
    )
    if not Path(commands[0]["argv"][0]).resolve().is_relative_to(kit):
        raise ValueError(
            "The simulation used an executable from outside the unpacked kit"
        )
    import vtk

    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(outcome["vtu"])
    reader.Update()
    grid = reader.GetOutput()
    if (
        not grid.GetNumberOfCells()
        or grid.GetPointData().GetArray("displacement_mm") is None
    ):
        raise ValueError("Missing volume displacement field")
    for key in ("strain", "stress_mpa", "von_mises_mpa"):
        if grid.GetCellData().GetArray(key) is None:
            raise ValueError(f"Missing interior field {key}")
    print(
        f"Packaged Rust solve passed: {outcome['free_dofs']} free DOFs, "
        f"{outcome['energy_n_mm']:.15g} N mm, {grid.GetNumberOfCells()} display cells."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("kit", "reference", "new_output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    check(args.kit, args.reference, args.new_output)
