"""Physical projections of integrated probe scores, with no interpolation."""

import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


def edges(x):
    return np.r_[x[0], 0.5 * (x[1:] + x[:-1]), x[-1]]


def plot():
    scores = np.load("maps.npz")
    metrics = json.loads(Path("metrics.json").read_text())["metrics"]
    x, y, z = [scores[k] for k in "xyz"]
    arms = ["bulk9", "cart9", "offset9"]
    fig, ax = plt.subplots(2, 2, figsize=(11.6, 7.8), layout="constrained")
    a = scores["bulk9"].sum(axis=-1)
    front = a[:, :, z >= z[-1] - 2].sum(axis=-1)
    bottom = a[:, :, z <= z[0] + 2].sum(axis=-1)
    vertical = a.sum(1)
    maximum = max(v.max() for v in (front, bottom, vertical))
    color = LogNorm(vmin=maximum * 1e-5, vmax=maximum)
    for axis, V, t, label in [
        (ax[0, 0], front, y, "Top 2 mm · sum over Z"),
        (ax[0, 1], bottom, y, "Bottom 2 mm · sum over Z"),
        (ax[1, 0], vertical, z, "All depths · sum over Y"),
    ]:
        pic = axis.pcolormesh(
            edges(x),
            edges(t),
            np.ma.masked_less_equal(V.T, 0),
            cmap="inferno",
            norm=color,
        )
        axis.set(
            aspect="equal",
            title=label,
            xlabel="X (mm)",
            ylabel=("Y" if t is y else "Z") + " (mm)",
        )
    fig.colorbar(
        pic,
        ax=[ax[0, 0], ax[0, 1], ax[1, 0]],
        location="left",
        label="Sum of squared work / diagonal (N mm, log scale)",
        shrink=0.8,
    )
    axis = ax[1, 1]
    names = ["platen", "base", "lower_bore", "upper_bore", "rest"]
    for i, (tag, title, color) in enumerate(
        zip(arms, ["THB", "Cartesian", "Offset"], ["#374a68", "#d87921", "#087e68"])
    ):
        m = metrics[tag]["2"]
        axis.barh(
            np.arange(len(names)) + (i - 1) * 0.25,
            [100 * m[k]["share"] for k in names],
            0.24,
            label=title,
            color=color,
        )
    axis.set_yticks(
        range(5), ["Top tangent", "Base outer", "Base bore", "Top bore", "Other"]
    )
    axis.invert_yaxis()
    axis.legend(loc="lower center", bbox_to_anchor=(0.5, -0.35), ncol=3, fontsize=9)
    axis.set_title("Share of total indicator · 2 mm tubes")
    axis.set_xlabel("Percent by Greville point")
    fig.suptitle(
        "Native U · independent Q2 tests · q9\nTHB projections and comparison of all three spaces",
        fontsize=15,
    )
    fig.savefig("r4.png", dpi=155)


if __name__ == "__main__":
    plot()
