"""Plot the measured section meshes and compare against the locally refined FEM."""

import json
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from skfem import MeshTet
from tutorial_pocket_maps import plot
from tutorial_pocket_section import grid, iga


def fem_dofs(path):
    return json.loads((path / "metrics.json").read_text())["quarter_free"]


def meshes(root, levels, output):
    fig, axes = plt.subplots(
        1,
        len(levels),
        figsize=(5 * len(levels), 4.8),
        layout="constrained",
        facecolor="#fffdfa",
    )
    for ax, level in zip(axes, levels):
        data = np.load(root / level / "fem.npz")
        mesh = MeshTet(data["points"], data["cells"])
        faces = mesh.facets[
            :,
            mesh.facets_satisfying(lambda x: np.isclose(x[0], 4), boundaries_only=True),
        ].T
        ax.set_facecolor("#e2eee9")
        ax.triplot(mesh.p[1], mesh.p[2], faces, color="#126554", lw=0.48)
        ax.set_aspect("equal")
        ax.set(xlim=(4, 6.1), ylim=(5.0, 7.23), xlabel="y (mm)", ylabel="z (mm)")
        ax.set_title(f"Wall target  ·  {int(level)} µm\n{fem_dofs(root / level):,} free DOFs per quarter", color="#143d37", weight="bold")
    fig.savefig(output, dpi=200, bbox_inches="tight")
    plt.close(fig)


def render(root, levels, out, a, b):
    meshes(root, levels[-3:], out / "pocket-local-mesh.png")
    c = np.load(root / levels[-1] / "cut.npy")
    plot(
        a,
        b,
        c,
        out / "pocket-local-reference.png",
        automatic="IGA C¹ · 21,048 free DOFs",
        reference=f"FEM · {fem_dofs(root / levels[-1]):,} free DOFs (¼)",
    )
    y, z, _ = grid()
    mask = (
        (np.abs(y - 4) <= 2)
        & (z >= 3.4)
        & np.isfinite(a)
        & np.isfinite(b)
        & np.isfinite(c)
    )
    for name, v in [("C0", a), ("auto", b)]:
        print(name, mask.sum(), np.percentile(abs(v[mask] - c[mask]), [50, 95, 100]))


if __name__ == "__main__":
    root, folder, out = map(Path, sys.argv[1:4])
    y, _, p = grid()
    render(
        root,
        sys.argv[4:],
        out,
        iga(folder, p).reshape(y.shape),
        iga(folder, p, "budget/result.json").reshape(y.shape),
    )
