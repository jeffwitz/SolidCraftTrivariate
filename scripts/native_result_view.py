"""Write native fitted or immersed solutions to ParaView VTU."""
import hashlib
import json
from pathlib import Path


def _read(path):
    return json.loads(Path(path).read_bytes())


def fieldcraft_resolution(count, requested):
    """Budget the display copy only. Never merge sides or discard a chart."""
    # FieldCraft 0.10.1 reserves 128 MiB for extracting a surface. Even a
    # compressed VTU can exceed this in the GUI. Bound both the scratch
    # topology and the six exposed sides of each disjoint chart lattice.
    cell_limit = 60_000
    face_limit = 60_000
    for n in range(requested, 0, -1):
        if count * n**3 <= cell_limit and count * 6 * n**2 <= face_limit:
            return n
    raise ValueError("Too many charts for the FieldCraft desktop display budget")


def export_result(
    run_dir, feature_path, job_path, engine, *, output_path=None,
    extended_sampler=None, fieldcraft=False,
):
    import numpy as np
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    from native_analysis.sample_nodal_fields import cells, evaluate

    run_dir = Path(run_dir)
    result = _read(run_dir / "result.json")
    equilibrium = None
    if result.get("field_basis") == "physical_q2_c1":
        from physical_desktop import backend, evaluator
        extended_sampler = evaluator(result, feature_path, job_path)
        if "equilibrium_indicator" in result or "equilibrium_leaf" in result:
            equilibrium = backend(indicator=True).sampler(result)
    if (result.get("face_extensions") or result.get("field_basis") == "experimental_affine_rational") and extended_sampler is None:
        raise ValueError("use the extended field evaluator for this trial")
    if extended_sampler is not None:
        evaluate = extended_sampler
    if result.get("field_basis") in ("recipe_rational_axial_c1", "recipe_rational_volume_c0"):
        from native_analysis.recipe_driver import view
        # All maps are regular up to their closed sides; no display offset.
        charts, evaluate = view(result, feature_path, job_path)
    else:
        body = _read(feature_path)["body"] if engine == "rust" else _read(run_dir / "analysis-body.json")
        parents = {p["id"]: p for p in body["parents"]}
        order = {} if engine == "rust" else {
            p["gismo_id"]: p["native_parent_id"]
            for p in _read(run_dir / "geometry-map.json")["parents"]}
        charts = cells(result, parents, order)
    material = _read(job_path)["material"]
    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetDataTypeToDouble()
    grid.SetPoints(points)
    quantities = {k: [] for k in ("displacement_mm", "displacement_norm_mm", "strain",
                                   "stress_mpa", "von_mises_mpa", "point_strain",
                                   "point_stress_mpa", "point_von_mises_mpa")}
    if equilibrium is not None:
        quantities["equilibrium_leaf"] = []
        eta = vtk.vtkDoubleArray()
        eta.SetName("equilibrium_global")
        eta.InsertNextValue(result["equilibrium_indicator"]["indicator"])
        grid.GetFieldData().AddArray(eta)
    factor = result.get("analysis_subdivisions", 2 ** result.get("analysis_h_level", 0))
    subdivisions = 2 if factor > 4 else (3 if factor >= 4 else 6)
    if fieldcraft:
        charts = list(charts)
        subdivisions = fieldcraft_resolution(len(charts), subdivisions)
    x = np.linspace(0, 1, subdivisions + 1)
    offsets = [(0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)]
    for parent, cell in charts:
        samples = np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
        # Clip only display samples on certified singular edges or vertices. Samples
        # and coordinates move together, so no stress is assigned to the rail.
        corners = cell.get("singular_corners", [])
        if "singular_vertex" in cell:
            corners = [cell["singular_vertex"]]
        for vertex in corners:
            corner = np.asarray(vertex, dtype=float)
            mask = (samples == corner).all(axis=1)
            samples[mask] += (1 - 2 * corner) / (4 * subdivisions)
        for (axis, upper), (other, side) in cell.get("rails", []):
            rail = (samples[:, axis] == upper) & (samples[:, other] == side)
            samples[rail, axis] += (-1 if upper else 1) / (2 * subdivisions)
        if extended_sampler is not None:
            # One-sided visualization samples, strictly inside each chart.
            samples = np.clip(samples, 1.e-5, 1 - 1.e-5)
        xyz, u = evaluate(parent, cell, samples, material, stresses=False, point_cloud=True)
        nodal_eps, nodal_sig, nodal_vm = evaluate(
            parent, cell, samples, material, stresses=True, point_cloud=True)
        lattice = samples.reshape(len(x), len(x), len(x), 3)
        centers = sum(lattice[a:a+subdivisions, b:b+subdivisions, c:c+subdivisions]
                      for a, b, c in offsets) / len(offsets)
        eps, sig, mises = evaluate(parent, cell, centers.reshape(-1, 3), material,
                                   stresses=True, point_cloud=True)
        if equilibrium is not None:
            local = equilibrium(cell, centers.reshape(-1, 3))
            quantities["equilibrium_leaf"].append(local[:, None])
        for key, data, size in (("displacement_mm", u, 3),
                                ("displacement_norm_mm", np.linalg.norm(u, axis=-1), 1),
                                ("point_strain", nodal_eps, 9), ("point_stress_mpa", nodal_sig, 9),
                                ("point_von_mises_mpa", nodal_vm, 1), ("strain", eps, 9), ("stress_mpa", sig, 9),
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
        target = grid.GetPointData() if name.startswith(("displacement", "point_")) else grid.GetCellData()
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
    path = Path(output_path) if output_path else run_dir / "result.vtu"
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
