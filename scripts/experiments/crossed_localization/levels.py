"""Render the actual initial and final physical leaf sizes, without stress data."""

from pathlib import Path
import json
import sys
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
from figures import green, ink, gray, paper
from profiles import A, Y, profile
import physical_hierarchy as hi
import physical_thb as mech


def draw(path, out):
    r = json.loads(path.read_text())
    body = json.loads((A / "feature.json").read_text())["body"]
    job = json.loads((A / "job.json").read_text())
    frame = {k: np.array(v) for k, v in r["frame"].items()}
    np.testing.assert_allclose(frame["axes"][:, 0], [0, -1, 0], atol=1.0e-12)
    marks = mech.sweep_markers(body, r["sampled_cells"], job, frame)
    first = [
        np.broadcast_to(a, (frame["n"][0], *a.shape))
        for a in mech.regions(frame, marks, 2)
    ]
    last = hi.unpack(frame["n"], r)
    wall = profile()["xz"]
    hist = r["thb_adaptivity"]["history"]
    fig, axes = plt.subplots(
        2, 2, figsize=(12, 7.8), gridspec_kw={"height_ratios": [0.85, 1]}
    )
    fig.subplots_adjust(
        left=0.075, right=0.975, bottom=0.15, top=0.81, hspace=0.28, wspace=0.17
    )
    fig.text(0.052, 0.93, "Where the physical grid refines", weight="bold", size=21)
    fig.text(
        0.052,
        0.88,
        f"XZ section at Y = {Y[0]} mm    /    The lower row enlarges the same right tip.",
        color=gray,
        size=12,
    )
    colors = ["#f2f1e7", "#d6e8df", "#92d8c6", "#41b69e", "#077d74", "#163a52"]
    for col, (area, run, stage) in enumerate(
        [(first, hist[0], "Geometry pilot"), (last, hist[-1], "Equilibrium refinement")]
    ):
        lay = hi.leaves(area)
        assert len(lay["levels"]) == run["leaves"]
        axes[0, col].set_title(
            f"{stage}  ·  {run['free_dofs']:,} free DOFs",
            loc="left",
            color=green,
            size=13,
            pad=10,
        )
        for level, (rows, scale) in enumerate(zip(lay["rows"], lay["scales"])):
            h = frame["h"] / scale
            plane = int((frame["origin"][1] - Y[0]) / h[0])
            xz = rows[rows[:, 0] == plane, 1:]
            corners = (xz[:, None] + [[0, 0], [1, 0], [1, 1], [0, 1]]) * h[1:] + frame[
                "origin"
            ][[0, 2]]
            for ax in axes[:, col]:
                ax.add_collection(
                    PolyCollection(
                        corners,
                        facecolors=colors[level],
                        edgecolors=paper if level >= 3 else "#679489",
                        linewidths=0.32,
                    )
                )
        for row, ax in enumerate(axes[:, col]):
            ax.fill(*wall.T, facecolor=paper, edgecolor=ink, lw=1.5)
            ax.set_aspect("equal")
            ax.set(
                xlim=(27, 36) if row else (-15, 37), ylim=(27, 36) if row else (21, 40)
            )
            ax.tick_params(labelsize=9)
            if not col:
                ax.set_ylabel("Z (mm)")
            if row:
                ax.set_xlabel("X (mm)")
            else:
                ax.plot(
                    [27, 36, 36, 27, 27],
                    [27, 27, 36, 36, 27],
                    ls="--",
                    lw=1.4,
                    color="#cf5726",
                )
    fig.legend(
        handles=[
            Patch(facecolor=c, edgecolor=gray, label=f"Level {i}")
            for i, c in enumerate(colors)
        ],
        ncol=6,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        frameon=False,
    )
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    draw(*map(Path, sys.argv[1:]))
