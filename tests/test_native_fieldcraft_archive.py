"""Optional acceptance with the actual FieldCraft External Results importer."""
from io import BytesIO
import json
import os
from pathlib import Path
import random
import struct
import sys
import tempfile
import unittest
from zipfile import ZipFile

try:
    import numpy as np
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
except ImportError:
    vtk = None  # The desktop kit installs VTK/NumPy; core Rust checkouts need neither.

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from native_fieldcraft_archive import export_archive


def compare_archive(vtu, archive, receipt):
    """Compare every tuple and cell in the frame that FieldCraft actually saved."""
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(vtu))
    reader.Update()
    grid = reader.GetOutput()
    with ZipFile(archive) as project:
        data = BytesIO(project.read("external.bin"))
        provenance = json.loads(project.comment)
    for name in ("engine", "field", "uuid", "revision", "study_id", "body_digest",
                 "job_sha256", "energy_n_mm", "reactions_n", "free_dofs"):
        if provenance[name] != receipt[name]:
            raise AssertionError(name)

    def number(fmt):
        return struct.unpack("<" + fmt, data.read(struct.calcsize("<" + fmt)))[0]

    assert data.read(8) == b"FCEXT002" and number("I") == 1
    assert data.read(number("H")) == b"mm" and number("d") == 0
    points = number("I")
    xyz = np.frombuffer(data.read(24*points), "<f8").reshape(points, 3)
    np.testing.assert_array_max_ulp(xyz, vtk_to_numpy(grid.GetPoints().GetData()) / 1000., maxulp=1)
    n = number("I")
    assert n == grid.GetNumberOfCells()
    for i in range(n):
        assert number("B") == grid.GetCellType(i) == vtk.VTK_HEXAHEDRON
        ids = grid.GetCell(i).GetPointIds()
        assert tuple(ids.GetId(i) for i in range(ids.GetNumberOfIds())) == struct.unpack("<8I", data.read(32))
    for count, arrays in [(points, grid.GetPointData()), (n, grid.GetCellData())]:
        required = {arrays.GetArrayName(i) for i in range(arrays.GetNumberOfArrays())}
        for _ in range(number("H")):
            name = data.read(number("H")).decode()
            width = number("B")
            saved = np.frombuffer(data.read(count*width*8), "<f8").reshape(count, width)
            original = arrays.GetArray(name)
            if original is not None:
                required.remove(name)
                expected = vtk_to_numpy(original).reshape(count, width)
            elif name == "equilibrium_global":
                expected = np.full((count, 1), receipt["equilibrium_indicator"]["indicator"])
            else:
                association = "point_" if name.startswith("point_") else ""
                tensor, component, *_ = name.removeprefix(association).split("_")
                tensor_name = "stress_mpa" if tensor == "stress" else "strain"
                axis = {"xx": 0, "yy": 4, "zz": 8, "xy": 1, "xz": 2, "yz": 5}[component]
                expected = vtk_to_numpy(arrays.GetArray(association + tensor_name))[:, axis:axis+1]
            np.testing.assert_array_equal(saved, expected, err_msg=name)
        assert not required, required
    assert not data.read(1)


def discontinuous_cells(path, rng, index):
    # The faces at x=1 coincide physically with distinct chart-local indices.
    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetDataTypeToDouble()
    grid.SetPoints(points)
    offset = np.array([rng.uniform(-20, 20) for _ in range(3)])
    scale = rng.uniform(.125, 4)
    for side in range(2):
        corn = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
        ids = vtk.vtkIdList()
        for x,y,z in corn:
            xyz = np.roll([x+side, y, z], index % 3)
            ids.InsertNextId(points.InsertNextPoint(*(offset + xyz*scale)))
        grid.InsertNextCell(vtk.VTK_HEXAHEDRON, ids)
    displacement = vtk_to_numpy(points.GetData()) * .01
    stress = np.stack([np.asarray([[k, .5*k, -.3*k], [.5*k, 2*k, .2*k], [-.3*k, .2*k, -k]]).reshape(9)
                       for k in (rng.uniform(1, 3), rng.uniform(5, 9))])
    tensors = stress.reshape(-1, 3, 3)
    deviator = tensors - np.trace(tensors, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    von_mises = np.sqrt(1.5 * (deviator**2).sum(axis=(1, 2)))
    for assoc, name, values in ((grid.GetPointData(), "displacement_mm", displacement),
                                (grid.GetPointData(), "displacement_norm_mm", np.linalg.norm(displacement, axis=1)),
                                (grid.GetCellData(), "stress_mpa", stress),
                                (grid.GetCellData(), "strain", stress * .01),
                                (grid.GetCellData(), "von_mises_mpa", von_mises)):
        array = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
        array.SetName(name)
        assoc.AddArray(array)
    if index % 2:
        for name in ("strain", "stress_mpa", "von_mises_mpa"):
            cell_values = vtk_to_numpy(grid.GetCellData().GetArray(name))
            values = np.repeat(cell_values, 8, axis=0)
            for vertex in range(8):
                values[vertex::8] *= 1 + vertex / 8
            array = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
            array.SetName("point_" + name)
            grid.GetPointData().AddArray(array)
    if index % 3:
        # Each display cell samples one of two distinct leaves.
        for target, name, values in [
            (grid.GetFieldData(), "equilibrium_global", [5.0]),
            (grid.GetCellData(), "equilibrium_leaf", [3.0, 4.0]),
        ]:
            array = numpy_to_vtk(np.asarray(values), deep=True)
            array.SetName(name)
            target.AddArray(array)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetDataModeToBinary()
    writer.SetInputData(grid)
    writer.SetFileName(str(path))
    assert writer.Write() == 1


@unittest.skipUnless(vtk and os.environ.get("FIELDCRAFT_EXTERNAL_CLI"), "set FIELDCRAFT_EXTERNAL_CLI to FieldCraft 0.10.1")
class NativeArchiveTests(unittest.TestCase):
    def test_roundtrip(self):
        rng = random.Random(67141)
        cli = os.environ["FIELDCRAFT_EXTERNAL_CLI"]
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            source, out = folder/"result.vtu", folder/"study.fieldcraft"
            for index in range(50):
                discontinuous_cells(source, rng, index)
                receipt = dict(engine="rust", field="polynomial-q2-c0", uuid="test",
                               revision=str(index), study_id=str(index), body_digest=str(index),
                               job_sha256="job", energy_n_mm=1., reactions_n=[1.,0.,0.], free_dofs=12)
                if index:
                    receipt["simulation_seconds"] = index / 4
                if index % 3:
                    receipt["equilibrium_indicator"] = dict(indicator=5.0)
                export_archive(source, receipt, cli, out)
                with ZipFile(out) as archive:
                    self.assertEqual(json.loads(archive.comment).get("equilibrium_indicator"),
                                     receipt.get("equilibrium_indicator"))
                    self.assertEqual(json.loads(archive.comment).get("simulation_seconds"),
                                     receipt.get("simulation_seconds"))
                compare_archive(source, out, receipt)
            before = out.read_bytes()
            with self.assertRaisesRegex(ValueError, "equilibrium"):
                export_archive(source, dict(receipt, equilibrium_indicator=dict(indicator=0.1)), cli, out)
            with self.assertRaises(ValueError):
                export_archive(source, receipt, cli, out, amplification=-1)
            self.assertEqual(before, out.read_bytes())
