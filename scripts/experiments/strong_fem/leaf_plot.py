"""Planar grid comparison from measured M5 data, without CAD artwork."""

from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from cycle_grid import make
from leaf_geometry import nets
from leaf_report import errors, load


def lines(k, tag):
    if tag in ("short", "transfer"):
        p = make(k, 6, tag)
        for grid in p.ids:
            xy = p.nodes[grid]
            xy = xy[:, :, :2] / xy[:, :, 2:]
            for rows in (xy[::2, :, :], xy.transpose(1, 0, 2)[::2, :, :]):
                for row in rows:
                    yield [row[0], row[-1]]
        return
    yield from rectangles(k, Path(f"{k}-{tag}.leaves"))


def rectangles(k, path):
    tiles = load_tiles(k)
    leaves = [
        (i, tuple(map(F, a)), tuple(map(F, b)))
        for i, a, b in json.loads(path.read_text())
    ]
    for tile in nets(tiles, leaves):
        h = np.array(tile["net"], float)[[0, 2, 3, 1, 0]]
        yield h[:, :2] / h[:, 2:]


def load_tiles(k):
    return json.loads(Path(k + ".tiles.json").read_text())[0]


def panel(x, tag, series, label):
    row = load("M5", series)
    m = errors("M5", tag, row, load("M5", "fem-short"))
    count = row["ndof"]
    e = m["holes_stress"]
    strokes = "".join(
        "M" + " ".join(f"{u:.3f},{116 - v:.3f}" for u, v in line)
        for line in lines("M5", tag)
    )
    return f"""<g transform="translate({x} 0)">
<text y="83" font-size="21" font-weight="bold">{label}</text>
<text y="111" font-size="17">{count:,} free DOFs · {e:.2f}% opening stress gap</text>
<g transform="translate(0 136) scale(2.8)" fill="none">
<path stroke="#1b5666" stroke-width=".104" d="{strokes}"/>
<circle cx="19" cy="68" r="7" stroke="#d24416" stroke-width=".85"/>
</g></g>"""


if __name__ == "__main__":
    left = panel(28, "short", "short-6-8", "Tensor refinement")
    right = panel(
        632, "strip-transfer-1", "strip-transfer-1-3-6-8", "Local rectangles · 1 mm"
    )
    Path(
        "grids.svg"
    ).write_text(f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 522">
<rect width="1220" height="522" fill="#ffffff"/>
<g fill="#163949" font-family="sans-serif">
<text x="28" y="38" font-size="25" font-weight="bold">M5 · Same native section and three thickness elements</text>
{left}{right}
<text x="28" y="501" font-size="16">Orange circles mark the six diagnostic probes. Errors use the same cubic FEM on the SolidCraft STEP.</text>
</g></svg>""")
