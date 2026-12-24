"""Locate second-stage cells and show the actual analysis partition."""

import json
from pathlib import Path
import numpy as np
from leaf_plot import lines, rectangles
from parts import part


def panel(k, left):
    d = part(k)
    cells = list(lines(k, "hybrid-1"))
    active = list(rectangles(k, Path(k + ".active.leaves")))
    probes = np.array(json.loads(Path(k + ".active.json").read_text()))[::2, :2]
    all_xy = np.vstack(active)
    lo, hi = all_xy.min(0), all_xy.max(0)
    center = (lo + hi) / 2
    span = max(hi - lo) * 1.24

    def render(cx, cy, scale, shift, zoom):
        def project(p):
            x, y = (p - shift) * [scale, -scale] + [cx, cy]
            return f"{x:.3f},{y:.3f}"

        def path(rows):
            return "".join("M" + " ".join(map(project, poly)) + "Z" for poly in rows)

        def visible(poly):
            return not zoom or np.all(
                (poly.max(0) >= center - span / 2) & (poly.min(0) <= center + span / 2)
            )

        mesh = path(poly for poly in cells if visible(poly))
        dots = ""
        for p in probes:
            x, y = project(p).split(",")
            dots += f'<circle cx="{x}" cy="{y}" r="{4 if zoom else 2}" fill="#b53c10" stroke="white" stroke-width="1"/>'
        return f"""<path d="{path(active)}" fill="#ffca82"/>
        <path d="{mesh}" stroke="#286076" stroke-width="{1 if zoom else 0.46}" fill="none"/>
        <path d="{path(active)}" fill="none" stroke="#bd4b0d" stroke-width="1.5"/>{dots}"""

    overview = render(144, 219, 2.52, np.array([d["L"], d["D"]]) / 2, False)
    zoom = render(430, 219, 258 / span, center, True)
    return f"""<g transform="translate({left},0)">
    <text x="12" y="65" font-weight="bold">{k} · {len(active)} active cells</text>
    <text x="300" y="65">Detail · {span:.2f} mm square</text>
    {overview}
    <clipPath id="window{k}"><rect x="301" y="90" width="258" height="258"/></clipPath>
    <g clip-path="url(#window{k})">{zoom}</g>
    <rect x="301" y="90" width="258" height="258" fill="none" stroke="#8ba9b3"/>
    </g>"""


if __name__ == "__main__":
    Path(
        "detail.svg"
    ).write_text(f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1184 415">
    <rect width="1184" height="415" fill="white"/>
    <g font-family="sans-serif" font-size="16" fill="#153946">
    <text x="24" y="30" font-size="21" font-weight="bold">Second-stage closure on the 1 mm hybrid grids</text>
    {panel("M7", 12)}{panel("M8", 601)}
    <text x="24" y="388">Orange outlines mark cells entering the second pass. Dots locate the paired field probes at two depths.</text>
    </g></svg>""")
