"""Optional publication renders of sampled rational block faces (NumPy, VTK, Pillow)."""

from pathlib import Path
import math
import json
import subprocess
import numpy as np
from PIL import Image
import vtk
from vtk.util.numpy_support import vtk_to_numpy

OUT = Path("docs/rtd/_static/atlas")


def bernstein(n, t):
    return [math.comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)]


def surface(block, side):
    degrees = block["degrees"]
    h = np.array(block["controls"], dtype=float).reshape(*(d + 1 for d in degrees), 4)
    axis = "uvw".index(side[0])
    h = np.take(h, 0 if side[1] == "0" else -1, axis)
    a, b = [
        np.array([bernstein(n - 1, t) for t in np.linspace(0, 1, 25)])
        for n in h.shape[:2]
    ]
    p = np.einsum("ui,vj,ijc->uvc", a, b, h)
    return p[:, :, :3] / p[:, :, 3:]


def actor(renderer, coords, lines, color, width=1):
    points = vtk.vtkPoints()
    cells = vtk.vtkCellArray()
    for row in coords:
        for p in row:
            points.InsertNextPoint(*p)
    n = len(coords)
    data = vtk.vtkPolyData()
    data.SetPoints(points)
    if lines:
        for i in range(0, n, width):
            for ids in [range(i * n, i * n + n), range(i, n * n, n)]:
                cells.InsertNextCell(n)
                for j in ids:
                    cells.InsertCellPoint(j)
        data.SetLines(cells)
    else:
        for i in range(n - 1):
            for j in range(n - 1):
                k = i * n + j
                cells.InsertNextCell(4, [k, k + 1, k + n + 1, k + n])
        data.SetPolys(cells)
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(data)
    obj = vtk.vtkActor()
    obj.SetMapper(mapper)
    prop = obj.GetProperty()
    prop.SetColor(*[int(color[i : i + 2], 16) / 255 for i in (0, 2, 4)])
    if lines:
        prop.LightingOff()
        prop.SetLineWidth(4 if width == 24 else 1.6)
    else:
        prop.SetAmbient(0.48)
        prop.SetDiffuse(0.52)
    renderer.AddActor(obj)


def render(model, name, eye):
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(1, 254 / 255, 250 / 255)
    window = vtk.vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetAlphaBitPlanes(1)
    renderer.SetBackgroundAlpha(0)
    window.SetSize(2400, 1600)
    window.SetMultiSamples(0)
    window.AddRenderer(renderer)
    vtk.vtkMapper.SetResolveCoincidentTopologyToPolygonOffset()
    blocks = {b["id"]: b for b in model["blocks"]}
    faces = model.get("design_faces") or [
        dict(block=k, side=a + b, feature="")
        for k in blocks
        for a in "uvw"
        for b in "01"
    ]
    for f in faces:
        p = surface(blocks[f["block"]], f["side"])
        accent = any(s in f["feature"] for s in ("fillet", "bore", "cut/"))
        if name == "cross":
            accent = "_col1_" not in f["block"]
        actor(renderer, p, False, "f3ae74" if accent else "9cd4bf")
        actor(renderer, p, True, "a65b30" if accent else "478579", 6)
        actor(renderer, p, True, "173b37", 24)
    camera = renderer.GetActiveCamera()
    camera.SetPosition(*eye)
    camera.SetViewUp(0, 0, 1)
    camera.ParallelProjectionOn()
    renderer.ResetCamera()
    window.Render()
    buf = vtk.vtkWindowToImageFilter()
    buf.SetInput(window)
    buf.SetInputBufferTypeToRGBA()
    buf.Update()
    rgb = vtk_to_numpy(buf.GetOutput().GetPointData().GetScalars()).reshape(
        1600, 2400, 4
    )[::-1]
    y, x = np.where(np.any(rgb != rgb[0, 0], axis=2))
    im = Image.fromarray(rgb[y.min() : y.max() + 1, x.min() : x.max() + 1])
    im.thumbnail((1400, 800), Image.Resampling.LANCZOS)
    im.save(OUT / (name + ".png"))
    window.Finalize()


if __name__ == "__main__":
    for key, name, eye in [
        ("fieldcraft_x64_y64", "bracket", (1.2, 1.6, 1)),
        ("plate_blind_pocket", "pocket", (1, -1.7, 1.8)),
        ("l_bracket_polygon_holes_and_pocket", "layered", (1, -1.7, 1.6)),
    ]:
        render(
            json.loads(Path(f"docs/site/data/{key}/{key}.model.json").read_text()),
            name,
            eye,
        )
    path = Path("build/atlas-cross.json")
    subprocess.run(
        [
            "target/debug/solidcraft-trivariate",
            "crossed-boolean",
            "tests/jobs/crossed_partial_rise3.recipe.json",
            "union",
            path,
        ],
        check=True,
    )
    render(json.loads(path.read_text()), "cross", (0.55, -1.8, 1.1))
