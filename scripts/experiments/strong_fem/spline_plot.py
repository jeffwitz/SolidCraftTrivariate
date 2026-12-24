"""Plan views of the reserved part. The plot is diagnostic only."""

from pathlib import Path
from cross_plot import paths, curve
from cross_trace import grids
from spline_cases import probes
from spline_body import verify
from spline_geometry import sections


def panel(k, dx, dy):
    d = verify(k)
    low, high, links = sections(d)
    base, upper = grids(low, links, 3, False)

    def path(lines):
        return "".join(
            "M" + " ".join(f"{u:.3f},{d['D'] - v:.3f}" for u, v in line)
            for line in lines
        )

    name = "Interior opening" if k.endswith("inside") else "Opening across the pad edge"
    out = [f'<text x="{dx}" y="{dy}" font-size="21" font-weight="bold">{name}</text>']
    rim = path([curve(tile, 0, 0) for tile in low if tile["d"][1] > 1])
    for i, (tiles, cuts) in enumerate([(low, base), (high, upper)]):
        x = dx + i * 529
        out.append(f'<g transform="translate({x} {dy + 16}) scale(10.3)">')
        out.append(
            f'<rect width="{d["L"]}" height="{d["D"]}" stroke="#cbd5da" stroke-width=".1" fill="#f3f6f7"/>'
        )
        if i:
            (a, b), (c, e) = d["foot"]
            out.append(
                f'<rect x="{a}" y="{d["D"] - e}" width="{b - a}" height="{e - c}" fill="#d2eee8"/>'
            )
        out.append(
            f'<path d="M{rim.replace("M", " ")}Z" fill="white" stroke="#d67632" stroke-width=".21"/>'
        )
        edges, interior = paths(tiles, cuts)
        out.append(
            f'<path d="{path(interior)}" fill="none" stroke="#84aeb9" stroke-width=".055"/>'
        )
        out.append(
            f'<path d="{path(edges)}" fill="none" stroke="#154257" stroke-width=".12"/>'
        )
        for u, v, z in probes(k):
            if (z > d["H"]) == bool(i):
                out.append(
                    f'<circle cx="{u}" cy="{d["D"] - v}" r=".28" fill="#c34617" stroke="white" stroke-width=".08"/>'
                )
        out.append("</g>")
    return "".join(out)


if __name__ == "__main__":
    Path(
        "profiles.svg"
    ).write_text(f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 900">
    <rect width="1080" height="900" fill="white"/>
    <g font-family="sans-serif" font-size="17" fill="#153946">
    <text x="24" y="33">Stock below · 3 × 3 per parent</text>
    <text x="553" y="33">Pad above · 5 × 5 per parent</text>
    {panel("rim-concave-inside", 24, 78)}
    {panel("rim-concave-cross", 24, 475)}
    <text x="24" y="875">Dark lines · native parents. Thin lines · analysis grid. Orange dots · physical probes above and below the joint.</text>
    </g></svg>""")
