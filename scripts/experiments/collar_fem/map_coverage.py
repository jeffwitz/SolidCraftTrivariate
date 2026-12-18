"""Show actual collar regions hit or missed by the retained-side rule."""

from collections import defaultdict
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import domain_fit as domain
from experiment import prepare
from coupling import paired
from model import maps, shape
from trace_coverage import expected


def outline(cell):
    s = np.linspace(0, 1, 16)
    z = s * 0
    uv = np.c_[np.r_[s, z + 1, 1 - s, z], np.r_[z, s, z + 1, 1 - s], np.zeros(64)]
    return maps(shape(uv, 64), cell[2])[0][:, ::2]


def draw(folder):
    m, rm, ties, s, j, depth = prepare()
    _, _, charts = domain.retained(m, rm, 2)
    front = domain.collar(s, j, depth, True)
    area = expected(front)[2]
    weights = defaultdict(float)
    for k, _, _, cell, _, w in paired(ties, charts, front, 20):
        if k == 2:
            weights[id(cell)] += float(w.sum())
    fig, ax = plt.subplots(figsize=(11, 6.6), layout="constrained")
    cmap = matplotlib.colormaps["RdBu_r"]
    norm = matplotlib.colors.Normalize(-1, 1)
    for (i, r, d), cell in front.parts.items():
        if d:
            continue
        points = outline(cell)
        ratio = weights[id(cell)] / area[id(cell)]
        if not ratio:
            print(
                "missed",
                i,
                r,
                "mm²",
                area[id(cell)],
                "xz extent",
                points.min(0),
                points.max(0),
            )
        ax.fill(
            *points.T,
            fc=cmap(norm(ratio - 1)) if ratio else "#141820",
            ec="#607887",
            lw=0.3,
        )
    ax.set(
        aspect="equal",
        xlabel="x (mm)",
        ylabel="z (mm)",
        title="Rear interface · order 20   |   black: no sample in the face",
    )
    fig.colorbar(
        matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap),
        ax=ax,
        shrink=0.82,
        label="Assigned area / actual area − 1 (clipped at +1)",
    )
    fig.savefig(folder / "coverage.png", dpi=150)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
