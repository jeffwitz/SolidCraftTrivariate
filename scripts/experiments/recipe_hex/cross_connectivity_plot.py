"""Draw the parent adjacency and the repeated-sheet witness of an audited edit."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from cross_incidence import read
from cross_connectivity import compare, parents, sheets

INK, TEAL, ORANGE, QUIET = "#163352", "#087e81", "#d86424", "#49647c"


def diagram(a, b, path):
    report = compare(a, b)
    ((first, second),) = report["same_parent_merges"]
    assert first + 1 == second and report["contract"] == "first"
    data = report["sheets"][first]
    (result,) = [w for w in data["witnesses"] if not w["changes"]]
    mapping = {i + k: j + k for i, j, n in result["parent_runs"] for k in range(n)}
    g, h = parents(a), parents(b)
    assert len(mapping) == len(g) == len(h)
    assert {(mapping[u], mapping[v]): g.edges[u, v] for u, v in g.edges} == dict(
        h.edges.items()
    )
    assert all(g.nodes[i] == h.nodes[j] for i, j in mapping.items())
    rows = sheets(a)
    affected = {a[i].parent for i in rows[first]}
    group = sorted(report["sheets"])
    assert group == list(range(min(group), max(group) + 1))
    assert all(len(rows[i]) == len(rows[first]) for i in group)
    assert len(rows) == len(sheets(b)) + 1
    fig = plt.figure(figsize=(13, 6.3), facecolor="white")

    def label(x, y, text, size=11, color=INK, bold=False):
        fig.text(
            x, y, text, fontsize=size, color=color, weight="bold" if bold else "normal"
        )

    label(0.04, 0.91, "C5    /    R2.00 → R2.10", 18, INK, True)
    label(
        0.04,
        0.859,
        "An oriented connectivity comparison   •   No spatial matching",
        12,
        QUIET,
    )
    label(0.04, 0.765, "01    Parent contacts", 14, INK, True)
    label(
        0.04,
        0.71,
        f"{len(g)} NURBS parents   /   {len(g.edges) // 2} neighbouring pairs",
    )
    ax = fig.add_axes([0.04, 0.158, 0.253, 0.5])
    adj = np.array(list(g.edges))
    ax.scatter(*adj.T, s=7, c=TEAL, marker="s", linewidths=0)
    ax.scatter(
        sorted(affected), sorted(affected), s=19, c=ORANGE, marker="s", linewidths=0
    )
    ax.set(xlim=(-1, len(g)), ylim=(len(g), -1), aspect="equal", facecolor="#f1f6fa")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    label(0.04, 0.092, "■  Same oriented parent contacts", 10, TEAL, True)
    label(
        0.04, 0.05, f"■  {len(affected)} parents lose one span layer", 10, ORANGE, True
    )
    label(0.35, 0.765, "02    Repeated sheets at the crossing", 14, INK, True)
    label(
        0.35,
        0.71,
        "A, B, C denote source-curve sets. Boxes show order, not length.",
    )
    ax = fig.add_axes([0.35, 0.265, 0.615, 0.387])
    ax.set(xlim=(-2, len(group)), ylim=(-0.2, 2.25))
    ax.axis("off")
    classes = {}
    for i, k in enumerate(group):
        owners = frozenset(t for j in rows[k] for t in a[j].skin if t)
        letter = chr(65 + classes.setdefault(owners, len(classes)))
        colour = ORANGE if k in (first, second) else (TEAL if letter == "B" else INK)
        for row in (1, 0):
            if row == 0 and k == second:
                continue
            width = 2 if k == first and row == 0 else 1
            x = i + width / 2
            y = row * 1.35
            ax.add_patch(
                Rectangle((i + 0.034, y), width - 0.068, 0.59, facecolor=colour)
            )
            ax.text(
                x,
                y + 0.295,
                letter,
                ha="center",
                va="center",
                fontsize=14,
                color="white",
                weight="bold",
            )
        target = i + 0.5 + (second - k - 0.5 if k in (first, second) else 0)
        ax.plot([i + 0.5, target], [1.31, 0.63], color=colour, lw=2, alpha=0.72)
        ax.text(
            i + 0.5, 2.10, str(k), ha="center", va="center", color=QUIET, fontsize=10
        )
    for j, (count, total) in enumerate(
        [(len(group) - 1, len(b)), (len(group), len(a))]
    ):
        ax.text(
            -1.98,
            j * 1.35 + 0.40,
            f"{total:,} hex total",
            weight="bold",
            color=INK,
            fontsize=10,
        )
        ax.text(
            -1.48,
            j * 1.35 + 0.14,
            f"{count} of {count + len(rows) - len(group)} sheets",
            color=QUIET,
            fontsize=10,
        )
    label(
        0.35,
        0.19,
        f"Sheets {first} + {second} → one   /   {len(rows[first])} fewer hexahedra",
        14,
        ORANGE,
        True,
    )
    label(
        0.35,
        0.115,
        "All remaining cells match in face orientation, degree, weight class,",
        11,
    )
    label(
        0.35,
        0.065,
        "constructor and boundary ownership. This is not a geometric knot removal.",
        11,
    )
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    import sys

    _, original, edited, output = sys.argv
    diagram(read(Path(original))[1], read(Path(edited))[1], output)
