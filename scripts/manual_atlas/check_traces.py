"""Check the serialized projection independently of the drawing helpers."""

from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree


def check_disk():
    root = ElementTree.parse(Path("docs/rtd/_static/atlas/disk.svg"))
    corners = {
        (Decimal(c.get("cx")), Decimal(c.get("cy"))) for c in root.findall("{*}circle")
    }
    sides = {"#2164ac": set(), "#872e70": set()}
    rim, rails = set(), set()
    for path in root.findall("{*}path"):
        points = [
            tuple(map(Decimal, s.split(",")))
            for s in path.get("d")[1:].rstrip("Z").split()
        ]
        if path.get("stroke") in sides:
            sides[path.get("stroke")].update((points[0], points[-1]))
        if points[0][0] < 690:
            continue
        if len(points) == 2:
            if "stroke-dasharray" not in path.attrib:
                start, end = points
                if end != (start[0], start[1] + 105):
                    raise ValueError(f"Incorrect axial translation at {start}")
                rails.add(start)
        elif len(points) == 33:
            # Visible endpoints of both families of isoparametric lines.
            rim.update(pt for pt in (points[0], points[-1]) if pt[1] > 145)
    if len(corners) != 12 or any(side != corners for side in sides.values()):
        raise ValueError("Both boundary families must meet at every marked corner")
    if len(rim) != 15 or rails != rim:
        raise ValueError(f"Disk and extrusion disagree at {rim ^ rails}")


if __name__ == "__main__":
    check_disk()
