"""Paired numerical errors with the same physical sampling and signed scale."""

import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from shaft_compare import grid, exact, vm
from shaft_maps import save, ink


def errors(root, key, s):
    data = json.loads((root / f"{key}-metrics.json").read_text())
    field = np.load(root / f"{key}-cut.npz")["s"]
    err = field - s
    den = np.sum(err**2)
    data["in_plane_share"] = np.sum(err[:, :2, :2] ** 2) / den
    data["axial_shear_share"] = 2 * np.sum(err[:, 2, :2] ** 2) / den
    data["axial_normal_share"] = np.sum(err[:, 2, 2] ** 2) / den
    return data, vm(field) - vm(s)


def pairs(root, out, report):
    s = exact(grid())[1]
    fig, axes = plt.subplots(
        2, 3, figsize=(11, 9), layout="constrained", sharex=True, sharey=True
    )
    div = LinearSegmentedColormap.from_list("signed", ["#114897", "#faf9ed", "#b52d12"])
    results = {}
    for i, (tag, label, levels) in enumerate(
        [("c0", "C⁰", [3, 4]), ("c1", "Selective C¹", [5, 7]), ("thb", "THB", [6, 8])]
    ):
        for n in levels:
            key = f"{tag}-{n}"
            a, da = errors(root, key, s)
            b, db = errors(root, "fem-" + key, s)
            gap = b["free_dofs"] / a["free_dofs"] - 1
            assert abs(gap) <= 0.01
            search = json.loads((root / f"{key}-search.json").read_text())
            results[key] = dict(iga=a, fem=b, gap=gap, search=search)
            if n == levels[0]:
                continue
            for j, (name, field, d) in enumerate([(label, da, a), ("P2 FEM", db, b)]):
                ax = axes[j, i]
                im = ax.imshow(
                    field.reshape(240, 192),
                    origin="lower",
                    extent=[-4.75, 4.75, 0, 12],
                    interpolation="nearest",
                    vmin=-0.12,
                    vmax=0.12,
                    cmap=div,
                )
                ax.set_title(f"{name}  ·  {d['free_dofs']:,} free DOFs", weight="bold")
                ax.axhline(10, color=ink, ls="--", lw=0.8)
                if i == 0:
                    ax.set_ylabel("Height (mm)")
                if j:
                    ax.set_xlabel("Signed radius (mm)")
    fig.colorbar(
        im,
        ax=axes,
        orientation="horizontal",
        shrink=0.8,
        pad=0.02,
        extend="both",
        label="Numerical − analytical von Mises (MPa)",
    )
    save(fig, out / "shaft-pairs.png")
    report.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    pairs(*map(Path, sys.argv[1:]))
