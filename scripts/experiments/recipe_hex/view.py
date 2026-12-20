"""Draw two actual annular cap meshes and their extrusions from the readback."""

from fractions import Fraction
import json
from math import comb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch
import numpy as np
from annulus import OUT


def arc(net, side, z):
    p = net[side, :, z, :]
    t = np.linspace(0, 1, 65)
    n = len(p) - 1
    pts = (
        np.column_stack([comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)])
        @ p
    )
    return pts[:, :3] / pts[:, 3:]


def draw(ax, path, solid):
    cells = {}
    for row in map(json.loads, path.read_text().splitlines()):
        data = np.array([[float(Fraction(v)) for v in h] for h in row["controls"]])
        net = data.reshape(*(d + 1 for d in row["degree"]), 4)
        cells[tuple(row["cell"])] = net
    n = len(cells) // 8
    ink = "#173447"
    colors = ["#7ddac7", "#d8e6f4"]

    def proj(p):
        x, y, z = p.T
        if solid:
            return np.c_[0.92 * x - 0.45 * y, 0.27 * x + 0.47 * y + 0.78 * z]
        return p[:, :2]

    def face(p, c):
        p = proj(p)
        ax.fill(p[:, 0], p[:, 1], color=c, ec=ink, lw=0.82, joinstyle="round")

    def outline(p, c):
        p = proj(p)
        ax.plot(*p.T, color=c, lw=2.1, solid_capstyle="round")

    if solid:
        # Only the two front-facing sides of the convex stock.
        for (r, i, k), net in cells.items():
            if r == 0:
                continue
            bottom = arc(net, -1, 0)
            delta = bottom[-1] - bottom[0]
            if proj(bottom)[-1, 0] - proj(bottom)[0, 0] < 0:
                continue
            top = arc(net, -1, -1)
            face(
                np.vstack((bottom, top[::-1])),
                "#98aec4" if abs(delta[1]) > abs(delta[0]) else "#b3c9df",
            )
        # The hole is visible through the top trim. Clip the inner walls to it.
        inside = proj(np.vstack([arc(cells[0, i, 3], 0, -1) for i in range(n)]))
        clip = PathPatch(Path(inside, closed=True), transform=ax.transData)
        for i in range(n):
            net = cells[0, i, 3]
            u = proj(arc(net, 0, -1))
            for a, b in zip(u, u[1:]):
                if b[0] >= a[0]:
                    continue
                poly = np.array([a, b, b - [0, 100], a - [0, 100]])
                patch = ax.fill(*poly.T, color="#28635f", ec="#28635f", lw=0.8)[0]
                patch.set_clip_path(clip)
        for k in range(4):
            inner = proj(np.vstack([arc(cells[0, i, k], 0, -1) for i in range(n)]))
            for a, b in zip(inner, inner[1:]):
                if b[0] < a[0]:
                    (line,) = ax.plot(
                        [a[0], b[0]], [a[1], b[1]], color="#7ddac7", lw=0.8
                    )
                    line.set_clip_path(clip)
            if k == 3:
                for i in range(n):
                    a = proj(arc(cells[0, i, k], 0, -1))[0]
                    u = proj(arc(cells[0, i, k], 0, -1))
                    if u[1, 0] < a[0]:
                        (line,) = ax.plot(
                            [a[0]] * 2, [a[1], a[1] - 100], color=ink, lw=0.9
                        )
                        line.set_clip_path(clip)
    total = []
    for r in range(2):
        for i in range(n):
            net = cells[r, i, 3]
            outer = arc(net, -1, -1)
            inner = arc(net, 0, -1)
            face(np.vstack((inner, outer[::-1])), colors[r])
            if r == 1:
                total.extend((proj(outer), proj(arc(cells[r, i, 0], -1, 0))))
    for i in range(n):
        outline(arc(cells[0, i, 3], 0, -1), "#006c62")
    ax.set_aspect("equal")
    a = np.vstack(total)
    margin = np.ptp(a, axis=0).max() * 0.04
    ax.set_xlim(a[:, 0].min() - margin, a[:, 0].max() + margin)
    ax.set_ylim(a[:, 1].min() - margin, a[:, 1].max() + margin)
    ax.axis("off")


def main():
    figure = plt.figure(figsize=(12, 7.1), facecolor="white")
    text = figure.text
    text(
        0.055,
        0.923,
        "Sketch to curved hexahedra",
        fontsize=21,
        weight="bold",
        color="#173447",
    )
    text(
        0.055,
        0.868,
        "J1    /    Exact rational geometry    •    Two radial layers    •    Four axial layers",
        fontsize=12,
        color="#3c5a71",
    )
    for i, (tag, label) in enumerate(
        [
            ("circle", "A   Circular opening   /   64 hexes"),
            ("through", "B   Through spline   /   72 hexes"),
        ]
    ):
        x = 0.045 + i * 0.487
        text(x + 0.01, 0.80, label, fontsize=13, weight="bold", color="#173447")
        for j in range(2):
            ax = figure.add_axes([x, [0.493, 0.062][j], 0.43, [0.285, 0.407][j]])
            draw(ax, OUT / f"{tag}.jsonl", j)
    text(
        0.055,
        0.026,
        "Views rescaled independently.  B: stock and first through removal only, before the transverse cut and edge treatments.",
        fontsize=10,
        color="#3c5a71",
    )
    figure.savefig(OUT / "sweeps.png", dpi=165)


if __name__ == "__main__":
    main()
