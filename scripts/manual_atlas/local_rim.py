"""Draw one quadrant and a meridian of three serialized native volumes."""

import argparse
import json
from math import comb
from pathlib import Path
import subprocess
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DARK = "#132e47"
TEAL = "#007977"
LINE = "#254864"
BLUE = "#dcedf6"


def curve(h):
    n = len(h) - 1
    t = np.linspace(0.0, 1.0, 61)
    q = (
        np.stack([comb(n, i) * t**i * (1 - t) ** (n - i) for i in range(n + 1)], axis=1)
        @ h
    )
    return q[:, :3] / q[:, 3:]


def boundary(h):
    return np.concatenate(
        [curve(v) for v in [h[:, 0], h[-1, :], h[::-1, -1], h[0, ::-1]]]
    )


def project(coords):
    x, y, z = coords.T
    return np.array([0.8 * x - 0.6 * y, 0.6 * (0.6 * x + 0.8 * y) + 0.8 * z])


def spans(parents):
    for p in parents:
        h = np.array(p["controls"]).reshape(*p["shape"], 4)
        n = p["degrees"][2]
        for k in range(0, h.shape[2] - 1, n):
            yield p["id"], k // n, h[:, :, k : k + n + 1]


def draw(axes, f, picked, old, accent):
    ax, cut = axes
    for a in axes:
        a.axis("off")
        a.set_aspect("equal")
    surfaces = []
    rows = list(spans(f["body"]["parents"]))
    for key, j, h in rows:
        corners = h[:: h.shape[0] - 1, :: h.shape[1] - 1, :: h.shape[2] - 1]
        if np.min(corners[..., :2]) < 0:
            continue
        edited = key not in old or (key in picked and j == 3)
        for axis in range(3):
            for i in (0, -1):
                face = np.take(h, i, axis=axis)
                points = boundary(face)
                front = np.all(points[:, 1] == 0)
                side = np.all(points[:, 0] == 0)
                top = np.allclose(points[:, 2], 8.0)
                # Display only native exterior regions plus the two cut faces.
                tags = [
                    g
                    for g in f["body"]["boundary_regions"]
                    if g["region"]["parent"] == key
                    and g["region"]["axis"] == axis
                    and g["region"]["upper"] == (i == -1)
                ]
                rim = any(
                    g["feature"] in ("feature/bore/wall", "feature/bore/upper_rim")
                    for g in tags
                )
                if not (top or rim or side or front):
                    continue
                if front:
                    cut.fill(
                        *points[:, [0, 2]].T,
                        color=accent if edited else BLUE,
                        ec=LINE,
                        lw=1.35,
                    )
                color = (
                    accent
                    if edited
                    else (
                        "#bedaea"
                        if front
                        else "#9ac2d7"
                        if side
                        else "#edf5fa"
                        if top
                        else "#78a8c0"
                    )
                )
                surfaces.append((int(front or side), project(points), color))
    for _, xy, color in sorted(surfaces, key=lambda a: a[0]):
        ax.fill(*xy, color=color, ec=LINE, lw=0.76)
    ax.set_xlim(-7.65, 10.05)
    ax.set_ylim(0.9, 17.1)
    cut.plot([4, 6, 6], [6, 6, 8], color=TEAL, lw=3.25, solid_capstyle="round")
    cut.plot([4, 4, 6], [6, 8, 8], color=LINE, ls=":", lw=0.95)
    cut.set_xlim(3.55, 7.15)
    cut.set_ylim(5.5, 8.35)
    cut.text(
        6.56, 6.93, "same\nparent", ha="center", va="center", color=LINE, fontsize=9
    )
    cut.text(
        5, 5.75, "same lower span", ha="center", va="center", color=LINE, fontsize=9
    )
    return len(rows)


def main(folder):
    from annulus import plate

    folder.mkdir(parents=True, exist_ok=True)

    def build(name, src, *args):
        out = subprocess.check_output(
            ["target/release/examples/compiled_sweep", *args],
            input=json.dumps(src).encode(),
        )
        (folder / f"{name}.json").write_bytes(out)
        return json.loads(out)

    bare = build("base", plate(4, 4, 0, 0), "compile", "aperture")
    names = ["chamfer", "fillet"]
    group = [bare] + [build(s, bare, "rim", "bore", s, "1", "1") for s in names]
    picked = {
        b["region"]["parent"]
        for b in bare["body"]["boundary_regions"]
        if b["lineage"]["role"] == "through_wall"
    }
    old = {p["id"] for p in bare["body"]["parents"]}
    assert len(picked) == 8
    fig = plt.figure(figsize=(13, 8.45), dpi=175, facecolor="white")
    fig.text(
        0.04,
        0.946,
        "One circular opening   /   the edit stops at the original faces",
        weight="bold",
        color=DARK,
        fontsize=20,
    )
    fig.text(
        0.04,
        0.903,
        "24 × 24 × 8 mm plate    •    Ø8 mm through hole    •    quadrant cutaway and enlarged radial section",
        color=LINE,
        fontsize=12,
    )
    for i, (f, label, accent) in enumerate(
        zip(
            group,
            ["Original rim", "1 × 1 mm chamfer", "R1 mm fillet"],
            ["#ffdc84", "#62ccc5", "#f5aa65"],
            strict=True,
        )
    ):
        left = 0.02 + 0.325 * i
        ax = fig.add_axes([left, 0.488, 0.31, 0.345])
        cut = fig.add_axes([left, 0.145, 0.31, 0.286])
        n = draw((ax, cut), f, picked, old, accent)
        x = left + 0.155
        fig.text(x, 0.85, label, weight="bold", ha="center", color=DARK, fontsize=15)
        fig.text(
            x,
            0.45,
            f"{n} hexes   /   {len(f['body']['parents'])} parents",
            ha="center",
            fontsize=12,
            color=DARK,
            weight="bold",
        )
        fig.text(
            x,
            0.092,
            f"{(n - 56) // 8} " + ("hex" if i == 0 else "hexes") + " per sector",
            ha="center",
            weight="bold",
            fontsize=12,
            color=LINE,
        )
    fig.text(
        0.5,
        0.026,
        "Teal lines: both complete joining faces stay unsplit.    •    All 56 other spans retain their knots and control points.",
        ha="center",
        fontsize=11,
        color=TEAL,
    )
    fig.savefig(folder / "local-rim.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    main(parser.parse_args().folder)
