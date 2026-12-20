"""Rebuild Figs. 11 and 12 from the three primary inputs and archived q12 fields."""

import json
from os import environ
from pathlib import Path
import sys
import numpy as np
from matplotlib.patches import Rectangle, Circle
from matplotlib.colors import Normalize
from style import (
    ROOT,
    FIGURE,
    RESULTS,
    INK,
    SLATE,
    SEA,
    GOLD,
    MINT,
    ICE,
    SAND,
    RED,
    data,
    panel,
    sheet,
    key,
    save,
)

sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "tests/references")]
from native_analysis.recipe_space import Space, columns, section  # noqa: E402
from sweep_analytical import kirsch  # noqa: E402


def export(fig, name):
    fig.savefig(FIGURE / f"{name}.png", dpi=240)
    save(fig, name)


def cases():
    cmd = Path(
        environ.get(
            "SCT_SWEEP_CERTIFIER", ROOT / "target/release/examples/physical-grid-cells"
        )
    )
    for tag in ["cylinder", "plate", "pocket"]:
        d = data(f"sweep-oracles/{tag}-primary.json")
        rows = columns(cmd, json.dumps(d["recipe"]).encode(), 4096)
        space = Space(rows)
        assert (
            len(rows) == d["12"]["analysis_cells"]
            and space.smooth == d["12"]["c1_faces"]
        )
        yield space


def cuts():
    fig = sheet(3.30)
    t = np.linspace(0, 1, 65)
    z = np.zeros_like(t)
    o = z + 1
    frame = np.column_stack([np.r_[t, o, 1 - t, z], np.r_[z, t, o, 1 - t]])
    for i, (space, title) in enumerate(
        zip(cases(), ["Solid shaft", "Through bore", "Blind recess"])
    ):
        x = i / 3
        panel(fig, x + 0.01, 0.947, chr(65 + i), title)
        ax = fig.add_axes([x + 0.065, 0.475, 0.202, 0.435])
        ax.set_aspect("equal")
        ax.axis("off")
        for c, chart in space.charts.items():
            column = [r for r in space.rows if r["column"] == c]
            color = (
                SAND
                if len(column) < column[0]["layers"]
                else (
                    MINT
                    if (column[-1]["wall"] or {}).get("side") == int(i == 0)
                    else ICE
                )
            )
            xy, *_ = section(chart, frame)
            ax.fill(*xy.T, fc=color, ec=INK, lw=0.83, joinstyle="round")
        ax.margins(0.02)
        # Schematic axial section. Use a straight cut parallel to x through
        # each hole axis. Interfaces shown here are axial joins only.
        ax = fig.add_axes([x + 0.032, 0.186, 0.268, 0.218])
        ax.set_xlim(0, 1)
        ax.set_ylim(-0.12, 1.14)
        ax.axis("off")
        for j in range(4):
            for k, (a, b) in enumerate([(0, 0.34), (0.34, 0.66), (0.66, 1)]):
                plug = k == 1 and i == 2 and j < 2
                if k == 1 and i and not plug:
                    continue
                ax.add_patch(
                    Rectangle(
                        (a, j / 4), b - a, 0.25, fc=SAND if plug else ICE, ec="none"
                    )
                )
                if j:
                    ax.plot(
                        [a, b],
                        [j / 4] * 2,
                        color=GOLD if i == 2 and j == 2 else SEA,
                        lw=1.6,
                    )
        outlines = [([0, 1, 1, 0, 0], [0, 0, 1, 1, 0])]
        if i == 1:
            outlines = [
                ([a, b, b, a, a], [0, 0, 1, 1, 0]) for a, b in ((0, 0.34), (0.66, 1))
            ]
        elif i == 2:
            outlines = [
                (
                    [0, 1, 1, 0.66, 0.66, 0.34, 0.34, 0, 0],
                    [0, 0, 1, 1, 0.5, 0.5, 1, 1, 0],
                )
            ]
        for xx, y in outlines:
            ax.plot(xx, y, lw=0.95, color=INK)
            ax.plot(xx[:2], [0, 0], lw=2.3, color=INK)
        ax.text(
            0.5,
            -0.35,
            f"{len(space.rows)} hexes   ·   {space.smooth} C¹ faces",
            ha="center",
            color=SLATE,
            fontsize=8,
        )
    key(
        fig,
        [
            ("axial C¹", SEA, "line"),
            ("floor station: C⁰", GOLD, "line"),
            ("material below recess", SAND),
        ],
        y=0.038,
    )
    export(fig, "11-sweeps")


def stress():
    fig = sheet(2.43)
    panel(fig, 0.008, 0.94, "A", "Stress at material sites")
    panel(fig, 0.50, 0.94, "B", "Two traces at the bore")
    d = data("sweep-oracles/plate-primary.json")
    a = d["reference"]["radius"]
    with np.load(RESULTS / "sweep-oracles/plate-primary-q12.npz") as v:
        take = v["xyz"][:, 2] == v["xyz"][:, 2].min()
        x, s = v["xyz"][take], v["stress"][take, 0, 0]
    assert len(x) == 144
    ax = fig.add_axes([0.055, 0.205, 0.28, 0.65])
    ax.set_aspect("equal")
    ax.add_patch(Circle((0, 0), a, fill=False, color=SLATE, lw=0.9))
    ax.add_patch(Rectangle((-10, -10), 20, 20, fill=False, color=SLATE, lw=0.9))
    im = ax.scatter(
        *x[:, :2].T, c=s, s=11, cmap="viridis", norm=Normalize(-10, 300), linewidth=0
    )
    ax.scatter(0, a, facecolor="white", s=30, edgecolor=RED, lw=1.3, zorder=4)
    ax.text(0, -1, "R4", ha="center", va="center", color=SLATE, size=8)
    ax.set_xticks([-10, 0, 10])
    ax.set_yticks([-10, 0, 10])
    ax.set_xlabel("x  (mm)", labelpad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cax = fig.add_axes([0.36, 0.205, 0.015, 0.545])
    fig.colorbar(im, cax=cax, ticks=[0, 100, 200, 300])
    cax.set_title("σxx\nMPa", fontsize=8, pad=4)
    ax = fig.add_axes([0.575, 0.225, 0.386, 0.524])
    ax.set_xlim(299.945, 300.155)
    ax.axvline(300, color=INK, lw=1.35, ls="--")
    ax.set_ylim(-0.56, 1.57)
    for i, tag in enumerate(["reserve", "primary"]):
        m = data(f"sweep-oracles/plate-{tag}.json")
        vals = np.array(m["12"]["peak_traces"])
        ref = kirsch(vals[:, :3], m["reference"]["radius"])[:, 0, 0]
        np.testing.assert_allclose(ref, 300)
        for j in range(2):
            h = vals[4 * j : 4 * (j + 1), -1]
            assert np.ptp(h) < 1.0e-7
            ax.plot(h[0], i, "o", color=[SEA, RED][j], ms=5)
            ax.text(
                h[0],
                i + 0.18,
                f"{h[0]:.3f}",
                size=7.6,
                ha="center",
                weight="bold",
                color=[SEA, RED][j],
            )
    ax.set_yticks([0, 1], ["R3.5", "R4"])
    ax.set_xticks(
        [299.95, 300, 300.05, 300.1, 300.15],
        ["299.95", "300", "300.05", "300.10", "300.15"],
    )
    ax.grid(axis="y")
    ax.set_xlabel("σxx   at  (0, R)    [MPa]", labelpad=3)
    fig.text(0.762, 0.815, "Kirsch: 300 MPa", ha="center", color=SLATE, size=8.5)
    export(fig, "12-kirsch")


if __name__ == "__main__":
    cuts()
    stress()
