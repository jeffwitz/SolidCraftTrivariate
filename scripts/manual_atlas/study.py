"""Render the existing S5.6 Rust fields on the retained half of the VTU grid."""

import zipfile
from pathlib import Path
import vtk
import numpy as np
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk
from PIL import Image


def draw(grid, name, point):
    plane = vtk.vtkPlane()
    plane.SetNormal(0, 1, 0)
    plane.SetOrigin(0, 5, 0)
    clip = vtk.vtkTableBasedClipDataSet()
    clip.SetInputData(grid)
    clip.SetClipFunction(plane)
    clip.Update()
    mapper = vtk.vtkDataSetMapper()
    mapper.SetInputConnection(clip.GetOutputPort())
    mapper.SetColorModeToMapScalars()
    if point:
        mapper.SetScalarModeToUsePointFieldData()
    else:
        mapper.SetScalarModeToUseCellFieldData()
    mapper.SelectColorArray(name)
    colors = vtk.vtkColorTransferFunction()
    maximum = 0.00064 if point else 5.5
    for t, col in enumerate(
        ("133c39", "21837a", "9cd8ba", "fff3c8", "f6ac61", "b6411b")
    ):
        colors.AddRGBPoint(
            t * maximum / 5, *[int(col[i : i + 2], 16) / 255 for i in (0, 2, 4)]
        )
    mapper.SetLookupTable(colors)
    mapper.SetScalarRange(0, maximum)
    mapper.InterpolateScalarsBeforeMappingOn()
    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().LightingOff()
    actor.GetProperty().EdgeVisibilityOn()
    actor.GetProperty().SetEdgeColor(0.11, 0.24, 0.21)
    ren = vtk.vtkRenderer()
    ren.AddActor(actor)
    ren.SetBackground(1, 254 / 255, 250 / 255)
    cam = ren.GetActiveCamera()
    cam.SetPosition(0.58, -1.7, 1)
    cam.SetViewUp(0, 0, 1)
    cam.ParallelProjectionOn()
    ren.ResetCamera()
    window = vtk.vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetSize(1600, 1400)
    window.AddRenderer(ren)
    window.Render()
    buf = vtk.vtkWindowToImageFilter()
    buf.SetInput(window)
    buf.Update()
    rgb = vtk_to_numpy(buf.GetOutput().GetPointData().GetScalars()).reshape(
        1400, 1600, 3
    )[::-1]
    y, x = np.where(np.any(rgb != rgb[0, 0], axis=2))
    image = Image.fromarray(rgb[y.min() : y.max() + 1, x.min() : x.max() + 1])
    image.thumbnail((780, 680), Image.Resampling.LANCZOS)
    return image


if __name__ == "__main__":
    with zipfile.ZipFile("docs/reviews/s56-singular-rust/reception.zip") as archive:
        file = archive.extract("fillet/rust.vtu", "build/atlas")
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(file)
    r.Update()
    grid = r.GetOutput()
    data = grid.GetPointData()
    length = numpy_to_vtk(
        np.linalg.norm(vtk_to_numpy(data.GetArray("displacement_mm")), axis=1),
        deep=True,
    )
    length.SetName("magnitude")
    data.AddArray(length)
    for name, point in [("magnitude", True), ("von_mises_mpa", False)]:
        draw(grid, name, point).save(Path("docs/rtd/_static/atlas") / (name + ".png"))
