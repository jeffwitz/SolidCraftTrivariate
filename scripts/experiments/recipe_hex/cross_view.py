"""Illustrate the delivered homogeneous controls. Samples are for display only."""

import argparse
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
from cross_archive import cells
from facecheck import kind
from oracle import mat

N = 12
INK = "#15344b"
COLORS = {
    "through": "#4fc3ad",
    "lateral": "#619fdc",
    "bevel": "#ffb443",
    "round": "#907ccd",
    "floor": "#b0c9f8",
}
RED = "#db3946"


def rgb(code):
    return tuple(int(code[i : i + 2], 16) / 255 for i in [1, 3, 5])


@lru_cache(None)
def sample(n):
    return mat(n - 1, np.linspace(0, 1, N + 1))


def geometry(path):
    groups = defaultdict(list)
    edges = defaultdict(set)
    samples = {}
    for cell, _ in cells(path):
        for (i, j), tag in cell.boundary.items():
            c = kind(tag)
            h = cell.net.take(-j, axis=i)
            if ((-1) ** i) * (2 * j - 1) < 0:
                h = h[::-1]
            f = np.einsum(
                "pi,qj,ijd->pqd",
                sample(len(h)),
                sample(h.shape[1]),
                h.astype(float),
                optimize=True,
            )
            p = f[..., :3] / f[..., 3:]
            groups[c].append(p)
            for e in [p[:, 0], p[-1], p[:, -1], p[0]]:
                k = tuple(sorted((tuple(e[0]), tuple(e[-1]))))
                edges[k].add(c)
                samples[k] = e
    return groups, edges, samples


def actor(xyz, faces, color, line=0, tube=0):
    grid = vtk.vtkPolyData()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(xyz.reshape(-1, 3), deep=True))
    grid.SetPoints(pts)
    t = vtk.vtkCellArray()
    t.SetData(
        faces.shape[-1],
        numpy_to_vtkIdTypeArray(faces.ravel().astype(np.int64), deep=True),
    )
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetResolveCoincidentTopologyToPolygonOffset()
    if line:
        grid.SetLines(t)
        mapper.SetRelativeCoincidentTopologyLineOffsetParameters(-1, -2)
    else:
        grid.SetPolys(t)
    if tube:
        tube_filter = vtk.vtkTubeFilter()
        tube_filter.SetInputData(grid)
        tube_filter.SetRadius(tube)
        tube_filter.SetNumberOfSides(10)
        tube_filter.CappingOn()
        tube_filter.Update()
        mapper.SetInputData(tube_filter.GetOutput())
    else:
        mapper.SetInputData(grid)
    a = vtk.vtkActor()
    a.SetMapper(mapper)
    m = a.GetProperty()
    m.SetColor(*rgb(color))
    if line:
        m.LightingOff()
        m.SetLineWidth(line)
    else:
        m.SetAmbient(0.38)
        m.SetDiffuse(0.62)
        m.SetInterpolationToFlat()
    return a


def render(data, inside, size):
    groups, edges, samples = data
    layers = {"bevel", "through", "lateral", "floor"} if inside else set(groups)
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    ren.TwoSidedLightingOn()
    universe = []
    lines = []
    seam = []
    for name in sorted(layers):
        xyz = np.stack(groups[name])
        idx = np.arange(xyz.size // 3).reshape(xyz.shape[:-1])
        universe.append(xyz.reshape(-1, 3))
        faces = np.stack(
            [idx[:, :-1, :-1], idx[:, 1:, :-1], idx[:, 1:, 1:], idx[:, :-1, 1:]],
            axis=-1,
        ).reshape(-1, 4)
        ren.AddActor(actor(xyz, faces, COLORS.get(name, "#d7e5ef")))
    for key, pair in edges.items():
        if pair == {"through", "lateral"} and inside:
            seam.append(samples[key])
        elif pair & layers:
            lines.append(samples[key])
    for curves, col, w, th in [(lines, INK, 1.8, 0), (seam, RED, 1.8, 0.15)]:
        if curves:
            pts = np.stack(curves)
            ren.AddActor(
                actor(pts, np.arange(len(pts) * (N + 1)).reshape(-1, N + 1), col, w, th)
            )
    eye = np.array([0.50, -1, 0.58] if not inside else [0.65, -1, 0.51])
    return snapshot(ren, universe, size, eye)


def snapshot(ren, universe, size, eye):
    """Use a common orthographic frame for the geometry and pressure plots."""
    eye = np.asarray(eye, float) / np.linalg.norm(eye)
    right = np.cross([0, 0, 1], eye)
    right /= np.linalg.norm(right)
    up = np.cross(eye, right)
    matrix = np.stack([right, up, eye], axis=1)
    x = np.concatenate(universe) @ matrix
    ext = np.ptp(x, axis=0)
    center = matrix @ ((x.min(0) + x.max(0)) / 2)
    camera = ren.GetActiveCamera()
    camera.ParallelProjectionOn()
    camera.SetPosition(*(center + eye * 400))
    camera.SetFocalPoint(*center)
    camera.SetViewUp(*up)
    camera.SetParallelScale(max(ext[1], ext[0] * size[1] / size[0]) * 0.525)
    ren.ResetCameraClippingRange()
    w = vtk.vtkRenderWindow()
    w.SetOffScreenRendering(True)
    w.SetSize(*(2 * i for i in size))
    w.SetMultiSamples(4)
    w.AddRenderer(ren)
    w.Render()
    shot = vtk.vtkWindowToImageFilter()
    shot.SetInput(w)
    shot.ReadFrontBufferOff()
    shot.Update()
    img = vtk_to_numpy(shot.GetOutput().GetPointData().GetScalars()).reshape(
        2 * size[1], 2 * size[0], 3
    )[::-1]
    result = Image.fromarray(img).resize(size, Image.Resampling.LANCZOS)
    w.Finalize()
    return result


def figure(source, output):
    data = geometry(source)
    im = Image.new("RGB", (2020, 1140), "white")
    pen = ImageDraw.Draw(im)

    def put(x, y, text, n=28, b=False, c=INK):
        font = ImageFont.truetype("DejaVuSans" + ("-Bold" if b else "") + ".ttf", n)
        pen.text((x, y), text, fill=c, font=font)

    put(56, 30, "Intersecting spline cuts   /   Curved hexahedra", 50, True)
    put(
        56,
        105,
        "C5    •    Drawn from the final rational control nets    •    Dark lines are element edges",
        28,
        c="#41647c",
    )
    for i, desc in enumerate(["A    Complete stock", "B    Cut walls, stock hidden"]):
        put(55 + 995 * i, 185, desc, 32, True)
        im.paste(render(data, bool(i), (965, 744)), (25 + 995 * i, 237))
    for pos, key, text in [
        (58, "through", "Through cut"),
        (410, "lateral", "Blind cut"),
        (698, "round", "Outer fillet"),
        (1010, "bevel", "Bevel"),
        (1225, "floor", "Blind floor"),
        (1520, "cross", "Intersection loop"),
    ]:
        pen.rounded_rectangle(
            (pos, 1020, pos + 38, 1058), radius=6, fill=COLORS.get(key, RED)
        )
        put(pos + 53, 1020, text, 28)
    put(
        58,
        1083,
        "Views scaled independently. Display tessellation only; not a Q2 approximation or a stress plot.",
        24,
        c="#41647c",
    )
    im.save(output)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    figure(args.source, args.output)
