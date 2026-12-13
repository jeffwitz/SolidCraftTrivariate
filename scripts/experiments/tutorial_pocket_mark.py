"""Show the support selection domain in physical coordinates."""

import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from native_analysis.sample_nodal_fields import evaluate
from tutorial_pocket_section import grid, iga


def mark(folder, root, output):
    result = json.loads((root / "result.json").read_text())
    body = json.loads((folder / "feature.json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    material = json.loads((folder / "job.json").read_text())["material"]
    distances = []
    for cell in json.loads((folder / "h2.json").read_text())["sampled_cells"]:
        xyz, _ = evaluate(
            parents[cell["native_parent_id"]],
            cell,
            np.full((1, 3), 0.5),
            material,
            stresses=False,
            point_cloud=True,
        )
        distances.append(np.linalg.norm(xyz[0] - [4, 4, 6.3]))
    marked = np.rint(np.array(distances) * 1e6) <= result["thb_radius_nm"]
    if marked.sum() != result["thb_marked"]:
        raise ValueError(
            "Mismatch between independently mapped centres and solver marks"
        )
    y, z, p = grid()
    ids = iga(folder, p, cell_values=np.arange(len(marked))).reshape(y.shape)
    valid = np.isfinite(ids)
    i = np.where(valid, ids, 0).astype(int)
    edge = (i != np.roll(i, 1, axis=0)) | (i != np.roll(i, 1, axis=1))
    fig, ax = plt.subplots(figsize=(7, 6), layout="constrained", facecolor="#fffdfa")
    ax.imshow(
        np.where(valid, np.where(edge, 2, marked[i]), np.nan),
        extent=[0, 8, 0, 7.2],
        origin="lower",
        interpolation="nearest",
        cmap=ListedColormap(["#d5ebe1", "#ffb371", "#194a42"]),
    )
    ax.scatter(4, 6.3, marker="+", s=160, c="#173f39", linewidths=2)
    ax.set(
        title="Orange cells form the refinement region",
        xlabel="y (mm)",
        ylabel="z (mm)",
    )
    fig.savefig(output, dpi=200)


if __name__ == "__main__":
    mark(*map(Path, sys.argv[1:]))
