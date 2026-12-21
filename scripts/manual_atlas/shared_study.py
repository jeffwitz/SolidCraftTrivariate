"""Draw the shared C5 revision and its two verified pressure studies, without solving."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

import cross_view
import turn_view
from cross_native import CONTEXT, compile_native
from space import Mesh
from fitted_study import verify
from jumps import recover
from maps import POISSON, YOUNG
from src.nurbs_body.compiled import boundary_faces

OUT = Path(__file__).resolve().parents[2] / "docs/rtd/reference/images"
INK = "#143633"


def study(folder, level, order):
    """Use the same archive checks as the tutorial, including the input snapshot."""
    receipt = json.loads((folder / "fitted.json").read_bytes())
    job = folder / "job.json"
    feature = folder / "feature.json"
    verify(receipt, feature, job, level, receipt["study_id"])
    problem = json.loads(job.read_bytes())
    if not (
        receipt.get("native_parents") == 64
        and receipt["hexes"] == 6574
        and problem["order"] == order
        and problem["material"] == dict(young_mpa=YOUNG, poisson=POISSON)
        and problem["loads"]
        == [dict(select=dict(feature="end"), vector_mpa=[0, 0, -1])]
        and problem["supports"]
        == [dict(select=dict(feature="start"), components=[0, 1, 2])]
    ):
        raise ValueError("Expected the nominal shared pressure study")
    return receipt


def surfaces(body):
    """Classify displayed edges by incident parent addresses, never by pixel distance."""
    groups, owners, tags = (defaultdict(c) for c in (list, set, set))
    lines = {}
    for item, net in boundary_faces(body):
        tag = item["metadata"]["support"]
        region = item["region"]
        h = np.einsum(
            "pi,qj,ijd->pqd",
            cross_view.sample(len(net)),
            cross_view.sample(net.shape[1]),
            net.astype(float),
            optimize=True,
        )
        points = h[..., :3] / h[..., 3:]
        groups[tag].append(points)
        for side in (0, -1):
            for edge, curve in [
                (net[side], points[side]),
                (net[:, side], points[:, side]),
            ]:
                key = frozenset(tuple(p[:3] / p[3]) for p in (edge[0], edge[-1]))
                owners[key].add(region["parent"])
                tags[key].add(tag)
                lines[key] = curve
    joins = {k: v for k, v in tags.items() if len(owners[k]) > 1 or len(v) > 1}
    if not 0 < len(joins) < len(lines):
        raise ValueError("Cannot distinguish parents and extracted spans")
    return (groups, joins, lines), (groups, tags, lines)


def pair(titles, images):
    fig = plt.figure(figsize=(12, 6), dpi=170)
    for i, (title, img) in enumerate(zip(titles, images, strict=True)):
        x = i / 2
        fig.text(x + 0.03, 0.925, title, size=15, color=INK, weight="bold")
        ax = fig.add_axes([x + 0.01, 0.138, 0.48, 0.752])
        ax.imshow(img, interpolation="none")
        ax.axis("off")
    return fig


def legend(fig, keys, x=0.5):
    fig.legend(
        handles=keys,
        loc="center",
        bbox_to_anchor=(x, 0.067),
        ncol=len(keys),
        handlelength=1,
        handletextpad=0.45,
        columnspacing=1.35,
        frameon=False,
        labelcolor=INK,
        fontsize=12,
    )


def geometry(body):
    parents, spans = surfaces(body)
    outer, walls = [
        cross_view.render(spans, inside, (980, 760)) for inside in (False, True)
    ]
    fig = pair(["A    Exposed faces", "B    Cut walls and floor"], [outer, walls])
    labels = [
        ("through", "Through"),
        ("lateral", "Blind"),
        ("floor", "Floor"),
        ("round", "Round"),
        ("bevel", "Bevel"),
    ]
    legend(
        fig,
        [Patch(color=cross_view.COLORS[tag], label=text) for tag, text in labels]
        + [Line2D([], [], lw=3, color=cross_view.RED, label="Intersection")],
    )
    fig.savefig(OUT / "c5-native.png")
    plt.close(fig)
    fig = pair(
        ["A    Parent and design boundaries", "B    Extracted span edges"],
        [cross_view.render(parents, True, (980, 760)), walls],
    )
    fig.text(
        0.5,
        0.055,
        "Same cut surfaces at the same scale   /   Red: intersection of the openings",
        color=INK,
        size=13,
        ha="center",
    )
    fig.savefig(OUT / "c5-extraction.png")
    plt.close(fig)


def pressure(mesh, folder, receipt):
    level = receipt["fitted_level"]
    field = recover(mesh, folder / "solution.npz")
    levels = field.space.levels
    if (
        max(levels) != level
        or sum(8 ** int(i) for i in levels) != receipt["thb_spans"]
        or field.space.nfree != receipt["free_dofs"]
    ):
        raise ValueError("Unexpected fitted space")
    points, lines, depth, vm = turn_view.wall_samples(field)
    fig = pair(
        [f"A    Fitted spans at L{level}", "B    Wall stress  /  von Mises (MPa)"],
        [turn_view.scene(points, depth, lines), turn_view.scene(points, vm)],
    )
    legend(
        fig,
        [
            Patch(color=c, label=f"L{i}")
            for i, c in enumerate(turn_view.LEVELS[: level + 1])
        ],
        x=0.25,
    )
    bar = plt.cm.ScalarMappable(
        norm=plt.Normalize(0, turn_view.LIMIT), cmap=turn_view.VM
    )
    fig.colorbar(
        bar,
        cax=fig.add_axes([0.57, 0.087, 0.36, 0.027]),
        orientation="horizontal",
        extend="max",
        ticks=[0, 2, 4, 6, 8],
    )
    fig.savefig(OUT / f"c5-pressure-l{level}.png")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("l0", type=Path)
    parser.add_argument("l3", type=Path)
    args = parser.parse_args()
    base, fine = study(args.l0, 0, 4), study(args.l3, 3, 6)
    feature = json.loads((args.l0 / "feature.json").read_bytes())
    if feature["context"] != CONTEXT or base["revision"] != fine["revision"]:
        raise ValueError("Both studies must use the same shared revision")
    print("Replaying the native revision", base["revision"])
    _, blocks, audit = compile_native(feature, replay=True)
    mesh = Mesh(blocks)
    if any(r["geometry_sha256"] != audit["sha256"] for r in (base, fine)):
        raise ValueError("The re-extracted maps do not match both receipts")
    print("Drawing boundaries from", audit["parents"], "parents")
    geometry(feature["body"])
    for folder, receipt in [(args.l0, base), (args.l3, fine)]:
        print("Sampling", receipt["thb_spans"], "field spans")
        pressure(mesh, folder, receipt)


if __name__ == "__main__":
    main()
