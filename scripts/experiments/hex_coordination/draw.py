"""Show actual changed cell centres and the longest propagated graph path."""

import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse.csgraph import shortest_path
from assign import directions
from prepare import ROOT


def longest(row, links, centers, faces):
    s = max(row["sheets"], key=lambda t: t["mm"])
    ids = s["axes"]
    idx = {a: i for i, a in enumerate(ids)}
    g = np.zeros((len(ids), len(ids)))
    for f, link in enumerate(links):
        if f in row["conflicts"]:
            continue
        for i, k, j, y in directions(link):
            a, b = 3 * i + k, 3 * j + y
            if a in idx and b in idx:
                g[idx[a], idx[b]] = np.linalg.norm(
                    centers[i] - faces[f]
                ) + np.linalg.norm(centers[j] - faces[f])
    distances, pred = shortest_path(g, directed=False, return_predecessors=True)
    i, j = np.unravel_index(distances.argmax(), distances.shape)
    np.testing.assert_allclose(distances[i, j], s["mm"])
    path = [j]
    while j != i:
        j = pred[i, j]
        path.append(j)
    return centers[np.array(ids)[path] // 3], centers[np.array(ids) // 3]


def main():
    fig, axes = plt.subplots(2, 3, figsize=(15, 7.8))
    fig.subplots_adjust(
        left=0.055, right=0.98, top=0.81, bottom=0.09, wspace=0.2, hspace=0.37
    )
    fig.text(
        0.055,
        0.949,
        "Propagation of coordinated tangential counts",
        fontsize=20,
        weight="bold",
        color="#13334c",
    )
    fig.text(
        0.055,
        0.89,
        "Full part   /   changed centres (teal)   /   sheet with longest path (gold)   /   centre path (red)   /   cells without plans omitted",
        fontsize=12,
        color="#425a68",
    )
    menus = json.loads(Path("feature-menus.json").read_text())
    links = list(
        map(json.loads, (ROOT / "feature/links.jsonl").read_text().splitlines())
    )
    p = np.asarray(menus["centres"])
    for col, (tag, title) in enumerate(
        [("125", "+25%"), ("200", "+100%"), ("free", "No global cap")]
    ):
        case = json.loads(Path("feature-" + tag + "-h0.json").read_text())
        row = case[tag]
        stats = row["metrics"]
        q = [int(i) for i in row["plan"]]
        changed = [
            int(i) for i, t in row["plan"].items() if case["base"]["plan"][i] != t
        ]
        path, sheet = longest(row, links, p, np.asarray(menus["faces"]))
        for ax, k in zip(axes[:, col], (1, 2)):
            ax.scatter(p[q, 0], p[q, k], s=9, color="#b7c5ce")
            ax.scatter(p[changed, 0], p[changed, k], s=11, color="#118079")
            ax.scatter(sheet[:, 0], sheet[:, k], s=22, color="#e49016")
            ax.plot(path[:, 0], path[:, k], "-o", color="#ac1735", lw=1.6, ms=3)
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_ylabel("XYZ"[k] + " (mm)")
            if k == 1:
                ax.set_title(
                    f"{title}   /   {stats['children']} children\n{stats['remaining']} conflicts   /   {stats['mm']:.1f} mm graph path",
                    fontsize=11,
                )
            else:
                ax.set_xlabel("X (mm)")
            ax.spines[["right", "top"]].set_visible(False)
    fig.savefig("propagation.png", dpi=150)


if __name__ == "__main__":
    main()
