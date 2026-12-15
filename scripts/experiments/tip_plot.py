"""Plot the changed joint splits at the top of each matched tip."""

import json
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from affine_space import prepare, basis
from tip_transition import find


def maps(folder):
    body = json.loads((folder / "feature.json").read_bytes())["body"]
    return body, {p["id"]: p for p in body["parents"]}


def plot(original, trial, path):
    source, old = maps(original)
    _, new = maps(trial)
    groups = list(find(source))
    fig, axes = plt.subplots(
        len(groups),
        2,
        squeeze=False,
        figsize=(9, 4 * len(groups)),
        layout="constrained",
    )
    u = np.linspace(0, 1, 201)
    for row, (a, b, _, frame, sign) in zip(axes, groups):
        for ax, parents, title in zip(
            row, (old, new), ("Original", "Joint transition")
        ):
            for parent, side in [(a, 1), (b, 0)]:
                c = dict(domain=[[0, 1], [0, 1], [0.5, 1]])
                prepare(parents[parent["id"]], c)

                def point(x, y):
                    pts = np.column_stack([x, y, np.ones_like(x)])
                    return (basis(c, pts)[0] @ c["field_xyz"])[:, frame[:2]]

                wall = point(u, 0 * u + side)
                split = point(0 * u + int(sign > 0), u)
                ax.plot(*wall.T, color="#173d39", lw=2.5)
                ax.plot(*split.T, color="#00836b", lw=2)
                tip = wall[-1 if sign > 0 else 0]
                ax.scatter(*tip, color="#cc5d26", zorder=3)
                if side:
                    start = wall[0 if sign > 0 else -1, 1]
            h = abs(start - wall[0 if sign > 0 else -1, 1])
            ax.set_xlim(tip[0] - 0.7 * h, tip[0] + 0.7 * h)
            ax.set_ylim(tip[1] - 0.7 * h, tip[1] + 0.7 * h)
            ax.set_title(title + " · top face", color="#173d39")
            ax.set_aspect("equal")
            ax.set_xlabel("mm")
            ax.ticklabel_format(useOffset=False)
    fig.savefig(path, dpi=130)


if __name__ == "__main__":
    plot(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
