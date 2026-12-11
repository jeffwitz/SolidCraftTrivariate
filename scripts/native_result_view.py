"""Write native polynomial Q2 solutions to ParaView VTU and open a field viewer."""
import hashlib
import json
from math import hypot, isfinite
from pathlib import Path
import shutil
import subprocess


def _read(path):
    return json.loads(Path(path).read_bytes())


def export_result(run_dir, feature_path, job_path, engine):
    import numpy as np
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    from native_analysis.sample_nodal_fields import cells, evaluate

    run_dir = Path(run_dir)
    result = _read(run_dir / "result.json")
    body = _read(feature_path)["body"] if engine == "rust" else _read(run_dir / "analysis-body.json")
    parents = {p["id"]: p for p in body["parents"]}
    order = {} if engine == "rust" else {
        p["gismo_id"]: p["native_parent_id"]
        for p in _read(run_dir / "geometry-map.json")["parents"]}
    material = _read(job_path)["material"]
    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetDataTypeToDouble()
    grid.SetPoints(points)
    quantities = {k: [] for k in ("displacement_mm", "displacement_norm_mm", "strain",
                                   "stress_mpa", "von_mises_mpa")}
    subdivisions = 6
    x = np.linspace(0, 1, subdivisions + 1)
    centers = (x[1:] + x[:-1])/2
    offsets = [(0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)]
    for parent, cell in cells(result, parents, order):
        xyz, u = evaluate(parent, cell, x, material, stresses=False)
        eps, sig, mises = evaluate(parent, cell, centers, material, stresses=True)
        for key, data, size in (("displacement_mm", u, 3),
                                ("displacement_norm_mm", np.linalg.norm(u, axis=-1), 1),
                                ("strain", eps, 9), ("stress_mpa", sig, 9),
                                ("von_mises_mpa", mises, 1)):
            if not np.all(np.isfinite(data)):
                raise ValueError(f"nonfinite field {key}")
            quantities[key].append(data.reshape(-1, size))
        start = points.GetNumberOfPoints()
        for pt in xyz.reshape(-1, 3):
            points.InsertNextPoint(*pt)
        for i, j, k in np.ndindex(subdivisions, subdivisions, subdivisions):
            ids = vtk.vtkIdList()
            for a, b, c in offsets:
                ids.InsertNextId(start + ((i+a)*len(x)+j+b)*len(x)+k+c)
            grid.InsertNextCell(vtk.VTK_HEXAHEDRON, ids)
    if grid.GetNumberOfCells() == 0:
        raise ValueError("no analysis cells to visualize")
    for name, chunks in quantities.items():
        target = grid.GetPointData() if name.startswith("displacement") else grid.GetCellData()
        arr = numpy_to_vtk(np.vstack(chunks), deep=True)
        arr.SetName(name)
        target.AddArray(arr)
    grid.GetPointData().SetActiveVectors("displacement_mm")
    grid.GetPointData().SetActiveScalars("displacement_norm_mm")
    grid.GetCellData().SetActiveScalars("von_mises_mpa")
    study_key = hashlib.sha256()
    for data in (Path(feature_path).read_bytes(), Path(job_path).read_bytes(), engine.encode()):
        study_key.update(len(data).to_bytes(8, "big"))
        study_key.update(data)
    study = vtk.vtkStringArray()
    study.SetName("study")
    study.InsertNextValue(f"{engine}-{study_key.hexdigest()[:12]}")
    grid.GetFieldData().AddArray(study)
    for name in ("strain_energy_n_mm", "reaction_force_n"):
        arr = numpy_to_vtk(np.asarray(result[name], dtype=float).reshape(1,-1), deep=True)
        arr.SetName(name)
        grid.GetFieldData().AddArray(arr)
    path = run_dir / "result.vtu"
    write_grid(grid, path)
    return path


def write_grid(grid, path):
    import vtk
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()
    if writer.Write() != 1:
        raise OSError(f"failed to write {path}")


def open_result(vtu, amplification=1.0, quantity="displacement_norm_mm"):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

    if quantity not in ("displacement_norm_mm", "von_mises_mpa"):
        raise ValueError("unknown display field")
    scale = float(amplification)
    if not isfinite(scale) or scale < 0:
        raise ValueError("deformation magnification must be finite and nonnegative")
    source = Path(vtu).resolve(strict=True)
    viewer = shutil.which("f3d") or shutil.which("paraview")
    if not viewer:
        raise RuntimeError("Installer F3D ou ParaView pour afficher le résultat VTU.")
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(source))
    reader.Update()
    grid = reader.GetOutput()
    u = grid.GetPointData().GetArray("displacement_mm")
    if u is None or grid.GetNumberOfCells() == 0:
        raise ValueError("VTU lacks displacement or display cells")
    # Keep result.vtu at its original positions for independent post-processing.
    study = grid.GetFieldData().GetAbstractArray("study")
    # Include the immutable study identity in an already-open viewer's title.
    name = study.GetValue(0) if study is not None else "result"
    if not name or not all(c.isascii() and (c.isalnum() or c == "-") for c in name):
        raise ValueError("invalid study label")
    path = source.with_name(f"{name}-{quantity}-x{scale:.17g}.vtu")
    if scale:
        points = grid.GetPoints()
        xyz = vtk_to_numpy(points.GetData()) + scale*vtk_to_numpy(u)
        points.SetData(numpy_to_vtk(xyz, deep=True))
    write_grid(grid, path)
    if Path(viewer).name == "f3d":
        bounds = grid.GetBounds()
        center = [(lo+hi)/2 for lo, hi in zip(bounds[::2], bounds[1::2])]
        diagonal = hypot(*(hi-lo for lo, hi in zip(bounds[::2], bounds[1::2])))
        eye = [c + diagonal*direction for c, direction in zip(center, (1.45, -1.45, 1.15))]
        args = [viewer, "--scalars=" + quantity, "--comp=0", "--bar", "--filename",
                "--camera-view-up=0,0,1", "--camera-position=" + ",".join(map(str, eye)),
                "--camera-focal-point=" + ",".join(map(str, center))]
        if quantity == "von_mises_mpa":
            args.append("--cells")
        return subprocess.Popen([*args, str(path)])
    return subprocess.Popen([viewer, "--data=" + str(path)])
