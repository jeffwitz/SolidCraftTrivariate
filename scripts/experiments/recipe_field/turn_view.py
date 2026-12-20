"""Display one-sided von Mises samples on the cut faces, never smooth across them."""

from pathlib import Path
import sys
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk
from PIL import Image, ImageDraw, ImageFont
from matplotlib.colors import LinearSegmentedColormap
from cross_view import snapshot, actor, INK, rgb
from space import load
from jumps import recover
from maps import geometry, constitutive
from readout import vm

LEVELS = ["#d5e0e9", "#95d8cd", "#30a79f", "#184976"]
VM = LinearSegmentedColormap.from_list(
    "pressure",
    [
        "#1d3664",
        "#2c79ac",
        "#24b4ad",
        "#a9dc9b",
        "#ffdd75",
        "#fa8a45",
        "#d33440",
        "#8a1749",
    ],
)
N = 16
LIMIT = 8.0


def square(t, side):
    p = np.stack(np.meshgrid(t, t, indexing="ij"), axis=-1).reshape(-1, 2)
    return np.insert(p, side[0], float(side[1]), axis=1)


def wall_samples(field):
    points = []
    stress = []
    lines = []
    depth = []
    mesh = field.space.mesh
    for e, faces in enumerate(mesh.tags):
        for side, tag in faces.items():
            if tag not in ("through", "lateral", "bevel", "floor"):
                continue
            level = field.space.levels[e]
            step = N // 2**level
            if N % 2**level:
                raise ValueError("incompatible display grid")
            p = square(np.linspace(0, 1, N + 1), side)
            x = geometry(mesh.nets[e], p)[0].reshape(N + 1, N + 1, 3)
            points.append(x)
            lines.extend([*x[::step], *x.swapaxes(0, 1)[::step]])
            depth.append(np.tile(rgb(LEVELS[level]), (N * N, 1)))
            mid = square((np.arange(N) + 0.5) / N, side)
            grad = field.evaluate(e, mid)[3]
            stress.append(vm(constitutive(grad)))
    v = np.concatenate(stress)
    if not np.isfinite(v).all():
        raise ValueError("invalid display samples")
    return np.array(points), np.array(lines), np.vstack(depth), VM(v / LIMIT)[:, :3]


def scene(x, colors, lines=None):
    index = np.arange(x.size // 3).reshape(x.shape[:-1])
    quads = np.stack(
        [index[:, :-1, :-1], index[:, 1:, :-1], index[:, 1:, 1:], index[:, :-1, 1:]],
        axis=-1,
    )
    surface = actor(x, quads.reshape(-1, 4), INK)
    surface.GetProperty().LightingOff()
    mapper = surface.GetMapper()
    assert mapper.GetInput().GetNumberOfCells() == len(colors)
    mapper.GetInput().GetCellData().SetScalars(
        numpy_to_vtk(np.rint(colors * 255).astype("uint8"), deep=True)
    )
    mapper.SetScalarModeToUseCellData()
    mapper.SetColorModeToDirectScalars()
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(1, 1, 1)
    renderer.AddActor(surface)
    if lines is not None:
        idx = np.arange(lines.size // 3).reshape(-1, N + 1)
        renderer.AddActor(actor(lines, idx, INK, 1.3))
    return snapshot(renderer, [x.reshape(-1, 3)], (960, 744), [0.65, -1, 0.51])


def figure(field, output):
    x, lines, depth, stress = wall_samples(field)
    image = Image.new("RGB", (2020, 1160), "white")
    pen = ImageDraw.Draw(image)

    def put(x, y, text, n=26, b=False, c=INK):
        font = ImageFont.truetype("DejaVuSans" + ("-Bold" if b else "") + ".ttf", n)
        pen.text((x, y), text, fill=c, font=font)

    put(52, 30, "Crossed spline cuts   /   Fitted THB under 1 MPa", 48, True)
    put(
        54,
        100,
        "Cut walls and blind floor only   •   Original curved geometry   •   Undeformed configuration",
        29,
        c="#41647c",
    )
    put(54, 180, "A    Field level and span edges", 32, True)
    put(1044, 180, "B    Von Mises stress on the walls (MPa)", 32, True)
    image.paste(scene(x, depth, lines), (24, 225))
    image.paste(scene(x, stress), (1024, 225))
    for i, c in enumerate(LEVELS):
        a = 65 + 228 * i
        pen.rounded_rectangle((a, 1008, a + 40, 1044), radius=6, fill=c)
        put(a + 52, 1010, f"L{i}  /  {2**i}×{2**i}")
    bar = VM(np.linspace(0, 1, 820), bytes=True)[:, :3]
    image.paste(Image.fromarray(np.repeat(bar[None], 28, axis=0)), (1085, 990))
    for j in range(5):
        put(1077 + 205 * j, 1024, str(2 * j) if j < 4 else "≥8", 24)
    put(
        55,
        1095,
        "Gauss 6. One-sided stresses at display tile centers; no nodal averaging. Colors saturate at 8 MPa. Not a peak bound.",
        25,
        c="#41647c",
    )
    image.save(output)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    figure(recover(load(), root / "Tq6.npz"), root / "walls.png")
