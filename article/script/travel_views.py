"""Travel figures: actual boundary displacements and raw U stress readback, not pressure scores."""

import argparse
from pathlib import Path
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
from style import (
    RESULTS,
    FIGURE,
    INK,
    SLATE,
    SEA,
    BLUE,
    RED,
    LILAC,
    MINT,
    ICE,
    sheet,
    panel,
    save,
)
from maps import Field
from space import load, Space, face
from travel import setup, select
from travel_score import imposed_field, profiles
from readout import controls, vm
from subprocess import run


def chart(axis, end, n):
    uv = np.moveaxis(np.indices((n + 1, n + 1)), 0, -1).reshape(-1, 2) / n
    return np.insert(uv, axis, float(end), axis=1)


def samples(s, patch, field, n=14):
    # Tile the actual face with independent sampling quads. Retain the
    # topological edge owners to distinguish the perimeter from patch limits.
    marked = set(patch)
    cells = []
    edges = {}
    for e, side in select(s.mesh, False):
        x, _, u, _ = field.evaluate(e, chart(*side, n))
        xy = x[:, :2].reshape(n + 1, n + 1, 2)
        z = -1000 * u[:, 2].reshape(n + 1, n + 1)
        mask = (e, side) in marked
        corners = face(s.mesh.corners[e], side)
        for d in [0, 1]:
            for k in [0, -1]:
                key = tuple(sorted(corners.take(k, axis=d)))
                edges.setdefault(key, []).append((xy.take(k, axis=d), mask))
        cells.append((xy, z, mask))
    return cells, edges


def draw(ax, tiles, style, mask=False):
    cells, edges = tiles
    if not mask:
        for xy, z, _ in cells:
            ax.pcolormesh(
                xy[:, :, 0], xy[:, :, 1], z, shading="gouraud", rasterized=True, **style
            )
    else:
        polys = [
            np.vstack([v[0], v[1:, -1], v[-1, -2::-1], v[-2:0:-1, 0]])
            for v, _, _ in cells
        ]
        ax.add_collection(
            PolyCollection(
                polys,
                facecolors=[MINT if m else ICE for _, _, m in cells],
                edgecolors=SLATE,
                linewidth=0.28,
            )
        )
    outer = [edge[0][0] for edge in edges.values() if len(edge) == 1]
    joint = [
        edge[0][0]
        for edge in edges.values()
        if len(edge) == 2 and edge[0][1] != edge[1][1]
    ]
    ax.add_collection(LineCollection(outer, color=INK, lw=0.76))
    if joint:
        ax.add_collection(LineCollection(joint, color=RED, lw=1.38))
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.margins(0.012)
    ax.axis("off")


def platen(root):
    fig = sheet(4.99)
    cmap = LinearSegmentedColormap.from_list(
        "down", ["#f6f7fa", "#72c6cd", "#127479", "#263d70", "#6e287e"]
    )
    style = dict(cmap=cmap, norm=Normalize(0, 3))
    s, full = setup(False)
    with np.load(RESULTS / "recipe-turn-thb/Tq6.npz") as old:
        geom = Space(load(), old["levels"])
        oldfield = Field(geom, old["u"])
    first = samples(geom, full, oldfield)
    second = samples(s, full, imposed_field(root, "U6", s, full))
    coarse, partial = setup(True)
    third = samples(coarse, partial, imposed_field(root, "local", coarse, partial))
    low = min(z.min() for tiles in (first, second, third) for _, z, _ in tiles[0])
    high = max(z.max() for tiles in (first, second, third) for _, z, _ in tiles[0])
    print("Displayed travel range (microns)", low, high, flush=True)
    if low < 0 or high > 3:
        style["norm"] = Normalize(min(np.floor(low), 0), max(3, np.ceil(high)))
    plots = [
        (first, "Pressure, L3"),
        (second, "Full travel, L3"),
        (third, "Selected faces, L0"),
        (third, "Partial travel, L0"),
    ]
    for i, (tiles, title) in enumerate(plots):
        x = 0.021 + 0.497 * (i % 2)
        y = 0.951 - 0.435 * (i // 2)
        panel(fig, x, y, "ABCD"[i], title)
        draw(fig.add_axes([x, y - 0.408, 0.455, 0.37]), tiles, style, i == 2)
    cb = fig.colorbar(
        ScalarMappable(**style),
        cax=fig.add_axes([0.543, 0.059, 0.386, 0.017]),
        orientation="horizontal",
        ticks=np.arange(style["norm"].vmin, style["norm"].vmax + 1),
    )
    cb.ax.set_title("Downward displacement (µm)", color=SLATE, fontsize=8.1, pad=3.5)
    cb.outline.set_visible(False)
    fig.legend(
        handles=[
            Patch(fc=MINT, label="Prescribed"),
            Patch(fc=ICE, label="Free"),
            Patch(fc=RED, label="Limit"),
        ],
        loc="center",
        bbox_to_anchor=(0.244, 0.065),
        ncol=3,
        handlelength=1,
        handletextpad=0.45,
        columnspacing=1.2,
    )
    save(fig, "09-travel")


def stresses(root):
    fig = sheet(3.0)
    panel(fig, 0.006, 0.919, "A", "Uniform travel: profile errors")
    panel(fig, 0.51, 0.919, "B", "Line B, 0.50 mm: local peak")
    with np.load(root / "stresses.npz") as fitted:
        raw = {"U6": fitted["U6"]}
    scores = profiles(raw)
    with np.load(RESULTS / "native-offset-thb/stresses.npz") as ref:
        raw.update({k: ref[k] for k in ["bulkYq9", "offsetYq9"]})
    with np.load(RESULTS / "dirichlet-crossing/stresses.npz") as ref:
        raw["Uref"] = ref["Uref"]
    labels = [
        ("bulkYq9", "Immersed", BLUE, "s", "--"),
        ("offsetYq9", "Hybrid", LILAC, "^", ":"),
        ("U6", "Fitted", SEA, "o", "-"),
        ("Uref", "FEM U", INK, "x", "-."),
    ]
    ax = fig.add_axes([0.112, 0.275, 0.337, 0.555])
    bx = fig.add_axes([0.585, 0.275, 0.393, 0.555])
    x = controls()["xyz"][1, 0]
    length = (
        np.linalg.norm(x[0] - x[-1]) + np.linalg.norm(np.diff(x, axis=0), axis=-1).sum()
    )
    t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=-1))]
    s = (t - t[scores["Uref"]["station"][1][0]] + length / 2) % length - length / 2
    idx = s.argsort()
    idx = idx[abs(s[idx]) < 1.6]
    for i, (tag, label, col, dot, ls) in enumerate(labels):
        if tag != "Uref":
            v = 100 * np.array(scores[tag]["vm"]).ravel()
            ax.scatter(v, np.arange(4) + 0.19 * (i - 1), marker=dot, s=20, color=col)
        y = vm(raw[tag][1, 0])
        k = y.argmax()
        bx.plot(s[idx], y[idx], ls=ls, color=col, lw=1.5, label=label)
        bx.plot(s[k], y[k], marker=dot, color=col, ms=5)
    ax.set(
        xlim=(0, 1.42),
        ylim=(3.47, -0.47),
        xlabel="Difference to FEM U (%)",
        yticks=range(4),
        yticklabels=["A / 0.50", "A / 1.00", "B / 0.50", "B / 1.00"],
    )
    bx.set(xlim=(-1.5, 1.5), xlabel="Distance from FEM peak (mm)", ylabel="VM (MPa)")
    ax.grid(axis="x")
    bx.grid(axis="y")
    bx.axvline(0, color=SLATE, lw=0.5, alpha=0.6)
    from matplotlib.lines import Line2D

    fig.legend(
        [
            Line2D([], [], c=col, marker=dot, lw=1.4, ms=4, ls=ls)
            for _, _, col, dot, ls in labels
        ],
        [text for _, text, *_ in labels],
        bbox_to_anchor=(0.5, 0.047),
        loc="center",
        ncol=4,
        handletextpad=0.5,
        handlelength=2.1,
    )
    save(fig, "10-travel-profiles")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", type=Path, nargs="?", default=RESULTS / "recipe-dirichlet"
    )
    root = parser.parse_args().root
    platen(root)
    stresses(root)
    for name in ["09-travel", "10-travel-profiles"]:
        run(
            [
                "pdftoppm",
                "-singlefile",
                "-scale-to",
                "1440",
                "-png",
                FIGURE / (name + ".pdf"),
                FIGURE / name,
            ],
            check=True,
        )
