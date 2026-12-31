"""An analytic volume oracle for tangent webs between disjoint annular eyes."""

import json
from fractions import Fraction
from math import acos, dist, fsum, pi, sqrt
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import integral, read
from drawing import features, transform
from same_plan import sketch_contacts
from webwalls import compare_walls


def reference(model):
    cylinders = [f for f in features(model) if f["type"] == "cylinder"]
    eyes = [f for f in cylinders if f["operation"] != "cut"]
    heights = [
        float(f["extent"]["distance"])
        for f in features(model)
        if f["type"] == "extrude" and f["operation"] == "join"
    ]
    disks = fsum(
        (-1 if f["operation"] == "cut" else 1)
        * pi
        * float(f["radius"]) ** 2
        * float(f["height"])
        for f in cylinders
    )

    def gap(a, b):
        # Subtract both circular segments from the trapezoid between
        # the two common tangents, independently of any saved endpoints.
        x, y = float(a["radius"]), float(b["radius"])
        length = dist(a["base"], b["base"])
        assert length > x + y
        c = (x - y) / length
        t = sqrt(1 - c * c)
        trapezoid = (x + y) * t * (length - c * (x - y))
        return trapezoid - x * x * (acos(c) - t * c) - y * y * (acos(-c) + t * c)

    return disks + fsum(
        h * gap(a, b) for h, a, b in zip(heights, eyes[:-1], eyes[1:], strict=True)
    )


def check_owners(model, proof):
    # Recover the two endpoints from the input. The history has
    # concentric bores, so matching on centre alone would be incorrect.
    sketches = {}
    supports = {}
    features_by_id = features(model)
    for f in features_by_id:
        if f["type"] == "sketch":
            sketches[f["id"]] = f["sketch"]
        if f["type"] == "cylinder":
            key = (*f["base"][:2], float(f["radius"]))
            assert key not in supports
            supports[key] = f"feature-{f['id']}"
    expected = {}
    for f in features_by_id:
        if f["type"] != "extrude":
            continue
        sk = sketches[f["sketch"]]
        for c in sk["curves"]:
            if c["type"] != "circle" or not c["construction"]:
                continue
            key = (*sk["points"][c["c"]]["pos"], c["r"])
            op = f"feature-{f['id']}"
            expected[f"{op}/sketch-{f['sketch']}/{c['id']}"] = op, supports[key]
    for row in proof:
        assert (row["line_operation"], row["disk_operation"]) == expected[row["guide"]]
        assert Fraction(row["support_limit_mm2"]) > 0


def compare(binary, model, changed=0, exact=True):
    with TemporaryDirectory() as work:
        source, result = Path(work) / "drawing.json", Path(work) / "out"
        source.write_text(json.dumps(model))
        subprocess.run([binary, source, result], check=True)
        proof = read(result / "sketch-contacts.json")
        assert {(g["line"], g["guide"]) for g in proof} == sketch_contacts(source)
        check_owners(model, proof)
        assert proof and all(c["exact"] for c in proof) == exact
        with (result / "changes.tsv").open() as f:
            moves = list(csv.DictReader(f, delimiter="\t"))
        assert len(moves) == changed
        for row in moves:
            x, y, a, b, local2 = (
                Fraction(row[k]) for k in ("x", "y", "X", "Y", "local_mm2")
            )
            assert 0 < ((a - x) ** 2 + (b - y) ** 2) * 10**12 <= local2
        body = read(result / "placed.body.json")
        compare_walls(features(model), moves, body)
        target = reference(model)
        for order in (12, 18):
            volume = fsum(integral(p, order) for p in body["parents"])
            assert abs(volume - target) < target * 1.0e-9, (volume, target)


if __name__ == "__main__":
    for name, changed in (("link2equal", 0), ("link3flat", 0), ("link2rational", 4)):
        drawing = read(Path(__file__).parent / "guided" / f"{name}.json")
        for frame in ((0,), (90, 8, 41, 2), (-90, -15, 23, 0.5)):
            print(name, frame, flush=True)
            compare(sys.argv[1], transform(drawing, *frame), changed)

    # Two independent construction sketches share points in the source.
    # After orientation and export their common tangent is irrational.
    model = read(Path(__file__).parent / "guided" / "link3flat.json")
    compare(sys.argv[1], transform(model, 17, 12, -7), 8, False)
