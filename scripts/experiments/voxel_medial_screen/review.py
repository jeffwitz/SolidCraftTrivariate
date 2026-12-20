"""Recount from individual distances, publish small readbacks and render the screen."""

from pathlib import Path
import json
import shutil
import numpy as np
import matplotlib.pyplot as plt

from run import RESULTS, GRIDS, rows

TAGS = ["conflict", "singular", "angle"]
LABELS = ["Face conflicts", "Nonregular cells", "Angle obstructions"]


def recount(name, out):
    report = Path(name + "-medial.json")
    folder = RESULTS / "curved-hex-inventory" / name
    groups = json.loads(report.read_text())
    cells = rows(folder, "cells")
    good = [i for i, c in enumerate(cells) if "n" in c["proofs"]["50"]]
    controls = [i for i, s in enumerate(rows(folder, "status")) if s == "match"]
    passing = set(TAGS)
    for i, rec in enumerate(groups):
        data = np.load(f"{name}-{i}.npz")
        assert rec["h"] == GRIDS[i][0] and tuple(rec["phase"]) == GRIDS[i][1]
        if name == "feature":
            roles = np.array(
                [
                    r["lineage"]["role"]
                    for r in json.loads(Path("feature.json").read_text())["body"][
                        "boundary_regions"
                    ]
                ]
            )
            mask = data["seam"] | data["end"]
            print("Exploratory: rays by boundary role for sheets / union")
            for role in ("cap_chamfer", "cap_fillet"):
                rays = roles[data["regions"]] == role
                print(role, int(rays.sum()), int(rays[mask].sum()))
        compact = {}
        for t in TAGS:
            record = rec["groups"][t]
            ids, matches = (data[t + "_" + key] for key in ("targets", "matches"))
            selected = controls if t == "conflict" else good
            assert len(ids) == record["n"] and np.isin(matches, selected).all()
            if t == "conflict":
                wanted = [
                    i for i, s in enumerate(rows(folder, "status")) if s == "conflict"
                ]
            else:
                wanted = [
                    i
                    for i, c in enumerate(cells)
                    if c["proofs"]["50"].get("reason", c["proofs"]["50"]["action"]) == t
                ]
            np.testing.assert_array_equal(wanted, ids)
            for k in ("union", "sheet"):
                d = data[t + "_" + k]
                for r in (1, 2, 3):
                    m = record[k + str(r)]
                    assert sum(d[i] <= r for i in ids) == m["hits"]
                    assert (
                        np.count_nonzero(d[selected] <= r) / len(selected) == m["raw"]
                    )
                    assert (
                        np.count_nonzero(d[matches] <= r) / matches.size == m["matched"]
                    )
            hit = record["union2"]
            a, b = hit["rate"], hit["matched"]
            if i > 0 and not (a >= 0.5 and a >= b + 0.15 and a >= 1.5 * b):
                passing.discard(t)
            print(
                name,
                i,
                t,
                record["n"],
                hit["hits"],
                *(round(100 * y, 2) for y in (a, hit["raw"], b, a - b)),
                "1/3 mm",
                *(round(100 * record["union" + str(j)]["rate"], 2) for j in (1, 3)),
            )
            compact.update(
                {key: data[key] for key in data.files if key.startswith(t + "_")}
            )
        np.savez_compressed(out / f"{name}-{i}-distances.npz", **compact)
    shutil.copy(report, out)
    return groups, passing


def plot(out, reports):
    fig, axes = plt.subplots(
        2, 3, figsize=(14, 8.5), gridspec_kw={"height_ratios": [1.1, 1]}
    )
    fig.subplots_adjust(
        left=0.055, right=0.98, bottom=0.07, top=0.81, hspace=0.48, wspace=0.25
    )
    fig.text(
        0.055,
        0.949,
        "Do medial junctions and sheet ends locate hex defects?",
        fontsize=20,
        weight="bold",
        color="#13334c",
    )
    fig.text(
        0.055,
        0.903,
        "Full part   /   0.2 mm grid A   /   1 mm slabs at mid-range   /   candidate sites, not certified surfaces",
        color="#425a68",
        fontsize=12,
    )
    d = np.load("feature-1.npz")
    p = d["points"] * d["h"] + d["origin"]
    regions = d["seam"], d["end"]
    for ax, (u, v, k) in zip(axes[0], [(0, 1, 2), (0, 2, 1), (1, 2, 0)]):
        cut = abs(p[:, k] - (p[:, k].min() + p[:, k].max()) / 2) < 0.5
        for m, color, size, label in [
            (cut, "#94a9bb", 2, "Sheets"),
            (cut & regions[1], "#097a77", 7, "Ends"),
            (cut & regions[0], "#cd4d21", 7, "Junctions"),
        ]:
            ax.scatter(p[m, u], p[m, v], s=size, c=color, label=label, linewidths=0)
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_title("XYZ"[u] + " / " + "XYZ"[v] + "   (mm)", fontsize=11)
    axes[0, 1].legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.10),
        ncols=3,
        frameon=False,
        markerscale=3,
    )
    for ax, t, header in zip(axes[1], TAGS, LABELS):
        y = np.arange(4)[::-1]
        scores = [entry["groups"][t]["union2"] for g in reports for entry in g[1:]]
        for key, dy, color, label in [
            ("rate", 0.17, "#cd4d21", "Target"),
            ("matched", -0.17, "#097a77", "Matched control"),
        ]:
            x = np.array([v[key] * 100 for v in scores])
            ax.barh(y + dy, x, height=0.32, color=color, label=label)
            for a, b in zip(x, y + dy):
                ax.text(a + 1.5, b, f"{a:.1f}", va="center", fontsize=9)
        ax.set_yticks(y, ["Full A", "Full B", "Prior A", "Prior B"])
        ax.set_xlim(0, 116)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_title(header, fontsize=12, weight="bold")
        ax.set_xlabel("Within 2 mm (%)")
    axes[1, 1].legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.10), ncols=2, frameon=False
    )
    for ax in axes.ravel():
        ax.spines[["right", "top"]].set_visible(False)
        ax.tick_params(labelsize=9, colors="#405570")
    fig.savefig(out / "screen.png", dpi=165)


if __name__ == "__main__":
    out = Path("publication")
    out.mkdir(exist_ok=True)
    full, passed = recount("feature", out)
    earlier, reserved = recount("before", out)
    joint = passed & reserved
    assert len(full) == len(earlier) == len(GRIDS)
    print("GO" if "conflict" in joint and len(joint) >= 2 else "STOP")
    plot(out, [full, earlier])
