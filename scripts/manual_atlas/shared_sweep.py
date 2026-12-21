"""Draw the manual's through plate or blind pocket from its native solution."""

import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.patches import Rectangle
from native_analysis.recipe_driver import view

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, TEAL, EDGE = "#142d46", "#007e83", "#184862"
FLOOR, RING, LAND = "#ffcf80", "#b1e0e0", "#d7e8f4"


def sample(folder, section, *, plate=False):
    feature, job = folder / "feature.json", folder / "job.json"
    result = json.loads((folder / "field/result.json").read_bytes())
    body = json.loads(feature.read_bytes())["body"]
    mat = json.loads(job.read_bytes())["material"]
    rows, at = view(result, feature, job)
    disk = {
        f["region"]["parent"]
        for f in body["boundary_regions"]
        if f["lineage"]["role"] == "pocket_floor"
    }
    expected = (16, 0, 64) if plate else (28, 12, 76)
    if (len(body["parents"]), len(disk), result["native_sweep_spans"]) != expected:
        raise ValueError("unexpected shared sweep layout")
    plane = 20 if plate else 0
    t = np.linspace(0, 1, 80)
    a, b = 0 * t, 0 * t + 1
    uv = np.concatenate(
        [np.c_[t, a], np.c_[b, t], np.c_[t[::-1], b], np.c_[a, t[::-1]]]
    )
    grid = np.stack(np.meshgrid(t, t), axis=-1).reshape(-1, 2)
    field, intervals, stations = [], set(), set()
    for i, row in rows:

        def ev(points, z):
            xyz = np.c_[points, np.full(len(points), z)]
            return at(i, row, xyz, mat, stresses=False, point_cloud=False)

        if row["layer"] == 0:
            xy = ev(uv, 0.5)[0]
            color = (
                FLOOR
                if row["native_parent_id"] in disk
                else RING
                if row["wall"] is None
                else LAND
            )
            section.fill(*xy[:, :2].T, fc=color, ec=EDGE, lw=1)
        stations.add(ev(uv[:1], 1)[0][0, 2])
        if row["layer"] + 1 == row["layers"]:
            xyz, u = ev(grid, 1)
            field.append(
                [
                    v.reshape(len(t), len(t))
                    for v in (xyz[:, 0], xyz[:, 1], -1000 * u[:, 2])
                ]
            )
            for end in (a, b):
                x = ev(np.c_[t, end], 1)[0]
                if np.allclose(x[:, 1], plane):
                    intervals.add(tuple(sorted((x[0, 0], x[-1, 0]))))
    levels = sorted(stations)
    z = [3, 6, 9, 12] if plate else [1, 1 + 16 / 3, 1 + 32 / 3, 17]
    reaction = 1600 - 25 * np.pi if plate else 576 - 12 * np.pi
    np.testing.assert_allclose(levels, z)
    np.testing.assert_allclose(result["reaction_force_n"][2], reaction)
    return field, intervals, levels


def axial(ax, intervals, levels):
    # The section is schematic inside the yellow plug. Suppress its internal edges.
    ax.set(xlim=(-14, 14), ylim=(-1.3, 20))
    radius = min(abs(x) for span in intervals for x in span)
    top = levels[-1]
    ax.add_patch(Rectangle((-radius, 0), 2 * radius, levels[0], fc=FLOOR, ec=EDGE))
    for lo, hi in intervals:
        color = RING if min(abs(lo), abs(hi)) == radius else LAND
        ax.add_patch(Rectangle((lo, 0), hi - lo, top, fc=color, ec=EDGE))
        for z in levels[:-1]:
            floor = z == levels[0]
            ax.plot(
                [lo, hi],
                [z, z],
                color="#e69025" if floor else TEAL,
                lw=1.35,
                ls="-" if floor else "--",
            )
        ax.plot([lo, hi], [top, top], color="#2467ac", lw=2.2)
    for x in np.r_[np.linspace(-11, -4, 5), np.linspace(4, 11, 5)]:
        ax.annotate(
            "",
            (x, top + 0.08),
            (x, top + 2.05),
            arrowprops={"arrowstyle": "-|>", "color": "#2467ac", "lw": 1.5},
        )
    ax.plot([-12, 12], [0, 0], color=INK, lw=2.7)
    for x in np.linspace(-12, 12, 36):
        ax.plot([x - 0.38, x], [-0.48, 0], color=INK, lw=0.8)
    ax.text(0, 11.4, "void", size=11, color="#53677d", ha="center")
    ax.annotate(
        "1 mm",
        (0, levels[0]),
        (0, 4.4),
        ha="center",
        fontsize=10,
        arrowprops={"arrowstyle": "->", "color": INK},
    )
    ax.text(
        7.7, (levels[1] + levels[2]) / 2, "C¹", color=TEAL, weight="bold", ha="center"
    )
    ax.text(7.7, 1.7, "C⁰", color="#8a5309", weight="bold", ha="center")


def displacement(surface, field):
    norm = mpl.colors.Normalize(
        min(f[-1].min() for f in field), max(f[-1].max() for f in field)
    )
    for x, y, u in field:
        m = surface.pcolormesh(x, y, u, shading="gouraud", norm=norm, cmap="viridis")
        for edge in (
            (x[0], y[0]),
            (x[-1], y[-1]),
            (x[:, 0], y[:, 0]),
            (x[:, -1], y[:, -1]),
        ):
            surface.plot(*edge, color=INK, lw=0.55, alpha=0.68)
    return m


def through_plate(folder):
    fig = plt.figure(figsize=(14, 5.3), dpi=156)
    section, cut, surface = [
        fig.add_axes((x, 0.21, w, 0.64))
        for x, w in [(0.015, 0.27), (0.328, 0.314), (0.672, 0.27)]
    ]
    for ax, title in zip(
        (section, cut, surface),
        ("A   Loaded face", "B   Section at y = 20 mm", "C   Downward travel (µm)"),
        strict=True,
    ):
        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.text(ax.get_position().x0, 0.91, title, size=15, color=INK, weight="bold")
    field, intervals, levels = sample(folder, section, plate=True)
    for ax in [section, surface]:
        ax.set(xlim=(-1, 41), ylim=(-1, 41))
        ax.text(20, 20, "void", color=INK, ha="center", va="center", size=12)
    section.axhline(20, color=TEAL, lw=1.5, ls="--", xmin=0, xmax=0.37)
    section.axhline(20, color=TEAL, lw=1.5, ls="--", xmin=0.63, xmax=1)
    cut.set(xlim=(-1, 41), ylim=(-7, 24))
    for lo, hi in intervals:
        cut.add_patch(Rectangle((lo, 0), hi - lo, levels[-1], fc=LAND, ec=EDGE))
        for z in levels[:-1]:
            cut.plot([lo, hi], [z, z], color=TEAL, lw=1.3, ls="--")
        cut.plot([lo, hi], [0, 0], color=INK, lw=2.7)
        for x in np.linspace(lo, hi, 3, endpoint=False) + (hi - lo) / 6:
            cut.annotate(
                "",
                (x, levels[-1]),
                (x, levels[-1] + 4),
                arrowprops=dict(arrowstyle="-|>", color="#2467ac", lw=1.5),
            )
    for label, z in [("1 MPa", 18), ("void", 6), ("Fixed base", -3)]:
        cut.text(20, z, label, size=12, ha="center", va="center", color=INK)
    m = displacement(surface, field)
    fig.colorbar(m, cax=fig.add_axes([0.937, 0.235, 0.009, 0.59])).ax.tick_params(
        labelsize=9
    )
    for x, label in [
        (0.15, "16 volume parents"),
        (0.485, "4 axial spans per parent"),
        (0.81, "Computed on the top face"),
    ]:
        fig.text(x, 0.095, label, color=INK, size=13, ha="center")
    fig.savefig(folder / "through-plate.png")
    plt.close(fig)


def draw(folder):
    mpl.rcParams.update(
        {
            "font.size": 11,
            "text.color": INK,
            "axes.edgecolor": INK,
            "ytick.color": "#53677d",
        }
    )
    fig = plt.figure(figsize=(15, 5.75), dpi=170, facecolor="white")
    fig.text(
        0.035,
        0.925,
        "One native volume   /   blind elliptical pocket",
        weight="bold",
        size=21,
    )
    fig.text(
        0.035,
        0.864,
        "24 × 24 × 17 mm     •     floor at z = 1 mm     •     1 MPa on the upper land     •     clamped base",
        size=13,
        color="#53677d",
    )
    fig.text(
        0.965,
        0.925,
        "SolidCraftTrivariate   /   U1",
        ha="right",
        color=TEAL,
        weight="bold",
        size=12,
    )
    axes = [
        fig.add_axes((x, 0.225, w, 0.55))
        for x, w in [(0.039, 0.245), (0.327, 0.306), (0.695, 0.245)]
    ]
    for ax, title in zip(
        axes,
        ("A   Native parents", "B   Axial spans", "C   Computed field"),
        strict=True,
    ):
        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.text(ax.get_position().x0, 0.78, title, weight="bold", size=14)
    section, cut, surface = axes
    field, intervals, levels = sample(folder, section)
    axial(cut, intervals, levels)
    for ax in (section, surface):
        ax.set(xlim=(-12.4, 12.4), ylim=(-12.4, 12.4))
    section.axhline(0, color=TEAL, ls="--", lw=1.6)
    section.text(-11.5, 0.4, "y = 0", color=TEAL, fontsize=10, weight="bold")
    m = displacement(surface, field)
    surface.text(0, 0, "void", color="#53677d", ha="center", va="center")
    fig.colorbar(m, cax=fig.add_axes([0.937, 0.249, 0.008, 0.5])).ax.tick_params(
        labelsize=8
    )
    for x, title, caption in (
        (0.161, "28 parents at z = 0.5 mm", "16 full height  +  12 below the floor"),
        (
            0.48,
            "76 spans in the complete volume",
            "Section y = 0  •  floor partitions omitted",
        ),
        (
            0.818,
            "Top surface  •  −u$_z$ (µm)",
            "Samples from the solved displacement field",
        ),
    ):
        fig.text(x, 0.174, title, ha="center", weight="bold")
        fig.text(x, 0.126, caption, ha="center", color="#53677d", size=10)
    fig.text(
        0.035,
        0.044,
        "Native NURBS  →  exact span extraction  →  rational displacement space    |    Geometry and load check, not a local stress benchmark.",
        size=10.4,
        color=TEAL,
    )
    fig.savefig(folder / "shared-volume.png", facecolor="white")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--plate", action="store_true")
    args = parser.parse_args()
    (through_plate if args.plate else draw)(args.folder)
