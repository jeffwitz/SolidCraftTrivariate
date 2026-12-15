"""Error maps and an additional interpolation-only diagnostic independent of the solve."""

from itertools import product
from pathlib import Path
import sys
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from shaft_weights import (
    CASES,
    read,
    classical,
    grid,
    exact,
    homogeneous,
    locations,
    samples,
    relative,
    vm,
)
from shaft_maps import save, ink


def interpolation(base):
    body = read(base / "body.json")
    p = grid()
    locs = list(locations(body, p))
    u, s = classical(p)
    report = {}
    for n in (3, 4):
        a = read(base / f"c0-{n}.json")
        for parent in body["parents"]:
            cells = [
                c for c in a["sampled_cells"] if c["native_parent_id"] == parent["id"]
            ]
            q = np.array(list(product((0, 0.5, 1), repeat=3)))
            lo, hi = np.array([v["domain"] for v in cells]).transpose(2, 0, 1)
            t = lo[:, None, :] + (hi - lo)[:, None, :] * q
            xyz = homogeneous(parent, t.reshape(-1, 3))[0]
            for v, b in zip(
                cells, classical(xyz)[0].reshape(len(cells), 27, 3), strict=True
            ):
                v["u_mm"] = b
        for weighted in (False, True):
            x, y = samples(a, locs, weighted)
            report[f"{n}-{weighted}"] = [relative(x, u), relative(y, s)]
            if weighted:
                assert relative(y, s) < 1e-10
    return report


def draw(out, panels, labels, titles, ref):
    fig, axes = plt.subplots(
        len(labels),
        len(titles),
        figsize=(11, 3.55 * len(labels)),
        layout="constrained",
        sharex=True,
        sharey=True,
    )
    colors = LinearSegmentedColormap.from_list(
        "signed", ["#114897", "#faf9ed", "#b52d12"]
    )
    for row, (label, fields) in enumerate(zip(labels, panels, strict=True)):
        for col, (title, field) in enumerate(zip(titles, fields, strict=True)):
            ax = axes[row, col]
            im = ax.imshow(
                (vm(field) - vm(ref)).reshape(240, 192),
                origin="lower",
                extent=[-4.75, 4.75, 0, 12],
                interpolation="nearest",
                cmap=colors,
                vmin=-0.12,
                vmax=0.12,
            )
            if row == 0:
                ax.set_title(title, weight="bold")
            if col == 0:
                ax.set_ylabel(label + "\nHeight (mm)")
            if row == len(labels) - 1:
                ax.set_xlabel("Signed radius (mm)")
            ax.axhline(10, color=ink, ls="--", lw=0.8)
            ax.text(
                0.5,
                0.04,
                f"Tensor error  {100 * relative(field, ref):.2e}%"
                if relative(field, ref) < 1e-6
                else f"Tensor error  {100 * relative(field, ref):.2f}%",
                transform=ax.transAxes,
                ha="center",
                color=ink,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.92),
            )
    fig.colorbar(
        im,
        ax=axes,
        orientation="horizontal",
        shrink=0.8,
        pad=0.02,
        extend="both",
        label="Numerical − analytical von Mises (MPa)",
    )
    save(fig, out)


def main(base, root, out, report):
    def fields(folder, prefix):
        return [np.load(folder / f"{prefix}{key}-cut.npz")["s"] for key in CASES[3:]]

    titles = [
        "C⁰  ·  24,264 DOFs",
        "Selective C¹  ·  22,242 DOFs",
        "THB  ·  25,326 DOFs",
    ]
    draw(
        out / "shaft-twist.png",
        [fields(root, "p-"), fields(root, "r-")],
        ["Polynomial", "Rational"],
        titles,
        classical(grid())[1],
    )
    draw(
        out / "shaft-weighted.png",
        [fields(base, ""), fields(root, "w-"), fields(base, "fem-")],
        ["Polynomial", "Rational", "Matched FEM"],
        [
            f"{title}\nFEM · {read(base / f'fem-{key}-metrics.json')['free_dofs']:,} free DOFs"
            for title, key in zip(titles, CASES[3:], strict=True)
        ],
        exact(grid())[1],
    )
    result = {name: read(root / f"{name}-metrics.json") for name in CASES}
    result["interpolation"] = interpolation(base)
    report.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
