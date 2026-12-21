"""Archive an already-solved native study using FieldCraft's external-result reader."""
import json
import math
from pathlib import Path
import tempfile
import zipfile

from fieldcraft_iga_bridge import run, sha256


def _write_display_copy(source, output, indicator):
    import vtk
    import numpy as np
    from vtk.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(source))
    reader.Update()
    grid = reader.GetOutput()
    if reader.GetErrorCode() or not grid.GetNumberOfCells() or not grid.GetNumberOfPoints():
        raise ValueError("Invalid native VTU display grid")
    # FieldCraft imports point and cell arrays only. Carry the scalar on
    # every cell of the display copy after checking it against the receipt.
    eta = grid.GetFieldData().GetArray("equilibrium_global")
    local = grid.GetCellData().GetArray("equilibrium_leaf")
    if grid.GetCellData().HasArray("equilibrium_global"):
        raise ValueError("Reserved equilibrium array")
    if indicator is not None or eta is not None or local is not None:
        if (not isinstance(indicator, dict) or eta is None or eta.GetNumberOfValues() != 1
                or local is None or local.GetNumberOfComponents() != 1
                or local.GetNumberOfTuples() != grid.GetNumberOfCells()
                or not math.isfinite(eta.GetValue(0)) or eta.GetValue(0) < 0
                or eta.GetValue(0) != indicator.get("indicator")):
            raise ValueError("Missing or inconsistent equilibrium indicator")
        values = vtk_to_numpy(local)
        if not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError("Invalid local equilibrium contributions")
        scalar = vtk.vtkDoubleArray()
        scalar.SetName("equilibrium_global")
        scalar.SetNumberOfTuples(grid.GetNumberOfCells())
        scalar.Fill(eta.GetValue(0))
        grid.GetCellData().AddArray(scalar)
    # FieldCraft stores nine-component tensors, but its contour selector only
    # offers scalar and vector arrays. Expose all independent physical entries.
    for fields, prefix in ((grid.GetCellData(), ""), (grid.GetPointData(), "point_")):
        if prefix and not fields.HasArray("point_stress_mpa"):
            continue
        _add_components(fields, prefix, grid.GetNumberOfPoints() if prefix else grid.GetNumberOfCells())
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetDataModeToBinary()
    writer.SetInputData(grid)
    writer.SetFileName(str(output))
    if writer.Write() != 1 or writer.GetErrorCode():
        raise OSError("Could not write FieldCraft display grid")
    return grid.GetNumberOfPoints(), grid.GetNumberOfCells(), bool(grid.GetPointData().HasArray("point_von_mises_mpa"))


def _add_components(fields, association_prefix, count):
    import numpy as np
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

    for name, prefix, suffix in (("stress_mpa", "stress", "_mpa"), ("strain", "strain", "")):
        array = fields.GetArray(association_prefix + name)
        if array is None or array.GetNumberOfComponents() != 9:
            raise ValueError(f"Missing native cell tensor: {name}")
        values = vtk_to_numpy(array)
        if len(values) != count or not np.isfinite(values).all():
            raise ValueError(f"Invalid native cell tensor: {name}")
        for component, index in (("xx", 0), ("yy", 4), ("zz", 8), ("xy", 1), ("xz", 2), ("yz", 5)):
            display = numpy_to_vtk(np.ascontiguousarray(values[:, index]), deep=True)
            display.SetName(f"{association_prefix}{prefix}_{component}{suffix}")
            fields.AddArray(display)


def export_archive(vtu, receipt, fieldcraft_cli, destination, *,
                   quantity="von_mises_mpa", amplification=1.0, raw_stress=False):
    """Save embedded external frames, units and study receipt in a portable project.

    No native solver or FieldCraft analysis step is invoked. Starting a new CLI
    session for readback also verifies that the view survives a normal open.
    """
    if quantity not in ("displacement_norm_mm", "von_mises_mpa"):
        raise ValueError("Unsupported initial FieldCraft contour")
    if not math.isfinite(amplification) or amplification < 0:
        raise ValueError("Invalid initial displacement scale")
    source = Path(vtu).resolve(strict=True)
    target = Path(destination).resolve()
    keys = ("engine", "field", "uuid", "revision", "study_id", "body_digest",
            "job_sha256", "energy_n_mm", "reactions_n", "free_dofs")
    provenance = {key: receipt[key] for key in keys}
    for key in ("equilibrium_indicator", "grid", "physical_grid_unavailable", "auto_continuity", "simulation_seconds", "relative_residual", "target_relative_residual", "analysis_subdivisions", "continuity", "field_basis", "c1_faces", "c1_interparent_faces", "c0_only_faces", "independent_scalar_dofs", "analysis_h_level", "parent_jump_rms_mpa", "jump_sample_order"):
        if key in receipt:
            provenance[key] = receipt[key]
    if receipt.get("engine") == "fitted-thb":
        if "native_parents" in receipt or "step_sha256" in receipt:
            for key in ("native_parents", "step_sha256"):
                provenance[key] = receipt[key]
        for key in ("geometry_sha256", "coefficients_sha256", "fitted_level", "hexes", "thb_spans", "jump_rms_mpa"):
            provenance[key] = receipt[key]
    if raw_stress:
        provenance["display"] = "Raw one-sided von Mises; peaks unverified"
    provenance["source_vtu_sha256"] = sha256(source)
    provenance["units"] = {"length": "mm", "stress": "MPa", "strain": "1",
                           "energy": "N mm", "reaction": "N"}
    with tempfile.TemporaryDirectory(dir=target.parent) as stage:
        stage = Path(stage)
        display = stage / "display.vtu"
        archive = stage / "study.fieldcraft"
        script = stage / "commands.json"
        indicator = receipt.get("equilibrium_indicator")
        points, cells, point_stress = _write_display_copy(source, display, indicator)
        if indicator is None and not raw_stress:
            # Fitted fields and older studies have no residual diagnostic.
            # Keep their raw stresses accessible by explicit field selection.
            quantity = "displacement_norm_mm"
        if quantity == "von_mises_mpa" and point_stress:
            quantity = "point_von_mises_mpa"
        view = {"field": quantity, "association": "cell" if quantity == "von_mises_mpa" else "point",
                "displacement": "displacement_mm", "scale": amplification, "show": True}
        def command_sequence(commands):
            script.write_text(json.dumps(commands), encoding="utf-8")
            return json.loads(run([str(fieldcraft_cli), "run", str(script), "--results"]))

        command_sequence([
            {"command": "results.import.vtu", "params": {"path": str(display), "unit": "mm"}},
            {"command": "results.external.view", "params": view},
            {"command": "file.save", "params": {"path": str(archive)}},
        ])
        # A ZIP comment travels with the original archive without changing any
        # FieldCraft part, its schema, or any of the hashes verified by its reader.
        with zipfile.ZipFile(archive, "a") as project:
            project.comment = json.dumps(provenance, allow_nan=False, sort_keys=True).encode()
        display.unlink()
        opened, info = command_sequence([
            {"command": "file.open", "params": {"path": str(archive)}},
            {"command": "results.external.view", "params": {}},
        ])
        if (opened.get("external_frames") != 1 or info["points"] != points or info["cells"] != cells
                or info["unit"] != "mm" or any(info["view"].get(k) != v for k, v in view.items())):
            raise ValueError("FieldCraft did not restore the embedded grid and requested view")
        for group, expected in (("point_fields", {"displacement_mm": 3, "displacement_norm_mm": 1}),
                                ("cell_fields", {"stress_mpa": 9, "strain": 9, "von_mises_mpa": 1})):
            if group == "cell_fields" and indicator is not None:
                expected.update(equilibrium_global=1, equilibrium_leaf=1)
            actual = {f["name"]: f["components"] for f in info[group]}
            if not expected.items() <= actual.items():
                raise ValueError(f"FieldCraft did not restore all {group}")
        archive.replace(target)
