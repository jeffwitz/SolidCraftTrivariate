"""Peak neighbourhoods at the fixed 0.5 mm inward offsets."""

from pathlib import Path
import argparse
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from model import OUT
from elasticity import vm

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--atlas", type=Path, help="atlas profiles.npz from atlas_check")
option = parser.parse_args().atlas
folder = (
    Path(__file__).resolve().parents[3]
    / "docs/results"
    / ("atlas-global-fem" if option else "wall-field-fem")
)
d = np.load(OUT / "compare.npz")
x = d["xyz"]
a = vm(d["reference"])
if option:
    fresh = np.load(option)
    np.testing.assert_array_equal(x, fresh["xyz"])
    np.testing.assert_array_equal(d["reference"], fresh["reference"])
    b = vm(fresh["fields"][1])
else:
    b = vm(np.load(OUT / "control.npy"))
c = vm(d["fields"][5])
assert d["tags"][5] == "L3q13"
fig, axes = plt.subplots(2, 2, figsize=(10, 6.1), sharex=True, sharey=True)
for i, j in np.ndindex(2, 2):
    ax = axes[i, j]
    u = x[i, 0]
    k = [u[:, 0].argmin(), u[:, 0].argmax()][j]
    ids = (np.arange(-120, 121) + k) % len(u)
    p = u[ids]
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    length -= length[120]
    for arr, color, style, name in [
        (a, "#0E2942", "-", "Reference FEM"),
        (
            b,
            "#16A38B",
            "--",
            "Global THB on fan (q8)" if option else "Global physical THB (archive)",
        ),
        (
            c,
            "#CE4B25",
            "-",
            "Fitted + local THB (previous)" if option else "Fitted + local THB (new)",
        ),
    ]:
        y = arr[i, 0]
        ax.plot(length, y[ids], style, c=color, lw=2, label=name)
        top = y.argmax()
        if top in ids:
            ax.scatter(
                length[ids == top],
                y[top],
                s=46,
                marker="o" if arr is not b else "x",
                color=color,
                zorder=5,
            )
    if i == 0:
        ax.set_title(["Left tip", "Right tip"][j], weight="bold", color="#0E2942")
    if not j:
        ax.set_ylabel("Section " + ("AB"[i]) + "  •  von Mises (MPa)")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(0, 7.15)
    ax.grid(color="#DCE5EC", lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)
fig.legend(
    *axes[0, 0].get_legend_handles_labels(),
    loc="upper center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, 0.942),
)
fig.suptitle("Stress near each tip, 0.5 mm inside the wall", weight="bold", size=15)
fig.supxlabel(
    "Signed arc length along the offset profile from each X extremum (mm)", fontsize=10
)
fig.tight_layout(rect=(0, 0.03, 1, 0.90))
fig.savefig(folder / "profiles.png", dpi=166)
