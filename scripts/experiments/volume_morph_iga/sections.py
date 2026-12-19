"""Illustrative plane cuts of the actual analysis spans, not contour sketches."""

from pathlib import Path
import sys
import json
from collections import defaultdict
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
import affine_space as af
from crossing import example


def surfaces(walls, pairs, result, n=13):
    spans, _, _, children, layout, _, _ = result
    uv = af.grid(*[np.linspace(0, 1, n)] * 2)
    ind = np.arange(n * n).reshape(n, n)[:-1, :-1].ravel()
    tris = np.vstack([ind[:, None] + o for o in ([0, 1, n], [1, n, n + 1])])
    faces = defaultdict(list)

    def add(c, k, s, tag):
        x = af.basis(c, np.insert(uv, k, s, axis=1), positions_only=True)
        faces[tag].append(x[tris])

    for i, k, s in [*walls, *[a for a, *_ in pairs]]:
        ids = children[i]
        if layout.get(i) == k:
            ids = [ids[-1 if s else 0]]
        for j in ids:
            add(spans[j], k, s, "Skin" if (i, k, s) in walls else "Original seams")
    for i, k in layout.items():
        for s in (0, 1):
            tag = "Wall guide" if (i, k, s) in walls else "Transition"
            add(spans[children[i][1]], k, s, tag)
    return {k: np.vstack(v) for k, v in faces.items()}


def section(triangles, y):
    d = triangles[:, :, 1] - y
    t = triangles[(d.min(1) < 0) & (d.max(1) >= 0)]
    a = t.reshape(-1, 3)
    b = np.roll(t, 1, axis=1).reshape(-1, 3)
    cross = (a[:, 1] < y) != (b[:, 1] < y)
    a, b = a[cross], b[cross]
    p = a + (b - a) * ((y - a[:, 1]) / (b[:, 1] - a[:, 1]))[:, None]
    return p[:, [0, 2]].reshape(-1, 2, 2)


def draw(faces, bad, y):
    fig, axes = plt.subplots(2, 1, figsize=(11, 12), layout="constrained")
    styles = {
        "Original seams": ("#b8c2c9", 0.55),
        "Transition": ("#d18d46", 1.0),
        "Wall guide": ("#00877b", 1.45),
        "Skin": ("#172f49", 1.65),
    }
    for ax, h in zip(axes, (y, bad[1])):
        for key, (color, width) in styles.items():
            seg = section(faces[key], h)
            print("section", h, key, len(seg))
            ax.add_collection(
                LineCollection(seg, colors=color, linewidths=width, capstyle="round")
            )
        ax.autoscale()
        ax.set_aspect("equal")
        ax.set_title(f"Y = {h:.3f} mm", loc="left")
        ax.set_xlabel("X (mm)")
        ax.set_ylabel("Z (mm)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[1].plot(bad[0], bad[2], "o", ms=10, mfc="none", mec="#ce2b41", mew=2)
    axes[1].annotate(
        "Largest sampled stress jump",
        bad[::2],
        xytext=(24, -43),
        textcoords="offset points",
        arrowprops=dict(arrowstyle="->", color="#ce2b41"),
        color="#ce2b41",
        bbox=dict(facecolor="white", edgecolor="none"),
    )
    axes[0].legend(
        handles=[
            Line2D([], [], color=c, lw=w + 0.7, label=k) for k, (c, w) in styles.items()
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 1.04),
        ncol=4,
        frameon=False,
    )
    fig.suptitle("Offset-driven spline layers   /   sampled sections", fontsize=17)
    fig.savefig("layers.png", dpi=180)
    fig.savefig("layers.pdf")


if __name__ == "__main__":
    _, pairs, walls, _, result = example(float(sys.argv[1]))
    bad = json.loads(Path("contacts.json").read_text())["old_c0"]["location_mm"]
    draw(surfaces(walls, pairs, result), bad, float(sys.argv[2]))
