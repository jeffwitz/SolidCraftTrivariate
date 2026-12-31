"""An analytic volume oracle for tangent webs of equal radius."""

import json
from math import dist, fsum, pi
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import integral, read
from drawing import features, transform
from same_plan import sketch_contacts


def reference(model):
    cylinders = [f for f in features(model) if f["type"] == "cylinder"]
    eyes = [f for f in cylinders if f["operation"] != "cut"]
    r = float(eyes[0]["radius"])
    assert all(float(f["radius"]) == r for f in eyes)
    heights = [
        float(f["extent"]["distance"])
        for f in features(model)
        if f["type"] == "extrude"
    ]
    disks = fsum(
        (-1 if f["operation"] == "cut" else 1)
        * pi
        * float(f["radius"]) ** 2
        * float(f["height"])
        for f in cylinders
    )
    # Each web overlaps exactly one semicircle of each adjacent eye.
    return disks + fsum(
        h * (2 * r * dist(a["base"], b["base"]) - pi * r**2)
        for h, a, b in zip(heights, eyes[:-1], eyes[1:], strict=True)
    )


def compare(binary, model):
    with TemporaryDirectory() as work:
        source, result = Path(work) / "drawing.json", Path(work) / "out"
        source.write_text(json.dumps(model))
        subprocess.run([binary, source, result], check=True)
        proof = read(result / "sketch-contacts.json")
        assert {(g["line"], g["guide"]) for g in proof} == sketch_contacts(source)
        assert proof and all(c["exact"] for c in proof)
        assert len((result / "changes.tsv").read_text().splitlines()) == 1
        body = read(result / "placed.body.json")
        target = reference(model)
        for order in (12, 18):
            volume = fsum(integral(p, order) for p in body["parents"])
            assert abs(volume - target) < target * 1.0e-9, (volume, target)


if __name__ == "__main__":
    for name in ("link2equal", "link3flat"):
        drawing = read(Path(__file__).parent / "guided" / f"{name}.json")
        for frame in ((0,), (90, 8, 41, 2), (-90, -15, 23, 0.5)):
            print(name, frame, flush=True)
            compare(sys.argv[1], transform(drawing, *frame))
