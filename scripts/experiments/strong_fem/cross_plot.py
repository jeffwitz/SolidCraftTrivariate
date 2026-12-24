"""Plan views from the actual rational maps and analysis cuts."""

from pathlib import Path
import numpy as np
from trace import basis1
from cross_trace import grids
from cross_body import verify
from cross_geometry import sections
from cross_sites import probes


def curve(tile, axis, t):
    a, b, _ = tile["d"]
    h = np.array(tile["net"], float).reshape(a + 1, b + 1, 3)
    # A radial line is straight. Only the angular direction needs tessellation.
    u, v = float(t), np.linspace(0, 1, 25 if axis == 0 and b >= 2 else 2)
    if axis:
        h = h.transpose(1, 0, 2)
        a, b = b, a
    points = basis1(b, v) @ np.einsum("i,ijk->jk", basis1(a, u), h)
    return points[:, :2] / points[:, 2:]


def paths(tiles, cuts):
    interior = []
    outlines = []
    for tile, grid in zip(tiles, cuts):
        for axis, values in enumerate(grid):
            for value in values:
                xy = curve(tile, axis, value)
                (outlines if value in (0, 1) else interior).append(xy)
    return outlines, interior


def panel(k, dx, dy):
    d = verify(k)
    low, high, links = sections(d)
    base, upper = grids(low, links, 4, False)
    x, y, r = d["x"], d["y"], d["r"]
    name = "Diameter" if k == "diameter" else "Offset chord"

    def path(lines):
        return "".join(
            "M" + " ".join(f"{u:.3f},{d['D'] - v:.3f}" for u, v in line)
            for line in lines
        )

    parts = [
        f'<text x="{dx}" y="{dy + 19}" font-size="21" font-weight="bold">{name} · radius {r} mm · offset {d["delta"]} mm</text>'
    ]
    for i, (tiles, cuts) in enumerate([(low, base), (high, upper)]):
        px = dx + 536 * i
        outlines, interior = paths(tiles, cuts)
        label = "Stock below" if i == 0 else "Pad above"
        parts.append(f'<text x="{px}" y="{dy + 50}">{label}</text>')
        parts.append(f'<g transform="translate({px} {dy + 64}) scale(10.3)">')
        parts.append(
            f'<circle cx="{x}" cy="{d["D"] - y}" r="{r}" fill="#fbe8d5" stroke="#b65c19" stroke-width=".09"/>'
        )
        if i:
            parts.append(
                f'<rect width="{d["L"]}" height="{d["D"]}" stroke="#c1d0d5" stroke-dasharray=".4 .36" stroke-width=".1" fill="none"/>'
            )
        parts.append(
            f'<path d="{path(interior)}" fill="none" stroke="#87acba" stroke-width=".055"/>'
        )
        parts.append(
            f'<path d="{path(outlines)}" fill="none" stroke="#164960" stroke-width=".125"/>'
        )
        for u, v, z in probes(k)[12:18]:
            if (z > d["H"]) == bool(i):
                parts.append(
                    f'<circle cx="{u}" cy="{d["D"] - v}" r=".30" fill="#c3440d" stroke="white" stroke-width=".075"/>'
                )
        parts.append("</g>")
    return "".join(parts)


if __name__ == "__main__":
    Path(
        "crossing.svg"
    ).write_text(f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 905">
    <rect width="1080" height="905" fill="white"/>
    <g font-family="sans-serif" font-size="17" fill="#153946">
    {panel("diameter", 24, 15)}
    {panel("chord", 24, 450)}
    <text x="24" y="886">Dark lines · native parents. Thin lines · final nested grid. Orange dots · six crossing probes.</text>
    </g></svg>""")
