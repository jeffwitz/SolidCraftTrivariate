"""Export one physical spline and optionally compare on identical physical samples."""

import argparse
import json
from pathlib import Path
import numpy as np
from physical_grid import field, load_trial
from trace_lift_vtu import export


def compare(vtu, paths):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(vtu))
    reader.Update()
    mesh = reader.GetOutput()
    x = vtk_to_numpy(mesh.GetPoints().GetData())
    vm = vtk_to_numpy(mesh.GetPointData().GetArray("point_von_mises_mpa"))
    tensor = vtk_to_numpy(mesh.GetPointData().GetArray("point_stress_mpa")).reshape(
        -1, 3, 3
    )
    print(
        json.dumps(
            dict(
                samples=len(x),
                max_vm_mpa=float(vm.max()),
                xyz_mm=x[vm.argmax()].tolist(),
            )
        )
    )
    job = json.loads((vtu.parent / "job.json").read_bytes())
    for path in paths:
        model = load_trial(path)
        if json.loads((path.parent / "job.json").read_bytes()) != job:
            raise ValueError("different mechanical jobs")
        model["coefficients"] = np.asarray(model["coefficients"])
        s = np.vstack(
            [
                field(model, pt, job["material"])[1]
                for pt in np.array_split(x, 1 + len(x) // 10000)
            ]
        )
        dev = s - np.eye(3) * np.trace(s, axis1=1, axis2=2)[:, None, None] / 3
        diff = np.abs(np.sqrt(1.5) * np.linalg.norm(dev, axis=(1, 2)) - vm)
        print(
            json.dumps(
                dict(
                    file=str(path),
                    max_vm_diff_mpa=float(diff.max()),
                    max_tensor_diff_mpa=float(
                        np.linalg.norm(s - tensor, axis=(1, 2)).max()
                    ),
                ),
                allow_nan=False,
            )
        )


def archive(cli, vtu, sol):
    from native_fieldcraft_archive import export_archive

    receipt = dict(
        engine=sol.get("engine", "SciPy"),
        field=sol["field_basis"],
        uuid=None,
        revision=None,
        study_id=vtu.stem,
        body_digest=sol["inputs"]["feature"],
        job_sha256=sol["inputs"]["job"],
        energy_n_mm=sol["strain_energy_n_mm"],
        reactions_n=sol["reaction_force_n"],
        free_dofs=sol["free_dofs"],
        relative_residual=sol["relative_residual"],
        simulation_seconds=sol["seconds"],
        continuity="physical grid C1",
    )
    if "thb" in sol:
        mode = "adaptive" if "thb_splits" in sol else "transverse"
        receipt.update(engine=sol["engine"] + " / " + sol["thb_solver"],
                       continuity=f"physical C1 THB, {len(sol['thb'])} {mode} levels")
    export_archive(vtu, receipt, cli, vtu.with_suffix(".fieldcraft"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solution", type=Path)
    parser.add_argument("--fieldcraft-cli", type=Path)
    parser.add_argument("--compare", nargs="*", type=Path, default=[])
    args = parser.parse_args()
    sol = load_trial(args.solution)
    export(args.solution.parent, args.solution.stem)
    vtu = args.solution.with_suffix(".vtu")
    compare(vtu, [args.solution, *args.compare])
    if args.fieldcraft_cli:
        archive(args.fieldcraft_cli, vtu, sol)
