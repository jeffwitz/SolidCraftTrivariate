"""An internal cusp is admissible only when its whole height has a neighbour."""

from math import fsum, pi
from fractions import Fraction
import json
import re
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import integral, read
from same_plan import sketch_contacts
from drawing import features, transform
from tangent_profiles import POSES

DRAWING = Path(__file__).parent / "guided" / "covered_station.json"


def guided(source):
    base, _, core, _ = features(source)
    sk = base["sketch"]
    i = len(sk["points"])
    j = len(sk["curves"])
    sk["points"].append(dict(id="padCenter", pos=core["base"][:2], fixed=False))
    sk["curves"].append(
        dict(
            id="padGuide",
            type="circle",
            c=i,
            r=float(core["radius"]),
            construction=True,
        )
    )
    sk["constraints"].append(dict(a=4, b=j, id="tangentToPad", type="tangent"))
    return source


def station(rng):
    data = read(DRAWING)
    shape, base, core, drill = features(data)
    length, w = rng.randrange(66, 88), rng.randrange(42, 52)
    r, a = rng.randrange(7, 10), rng.randrange(3, 6)
    d, x = rng.randrange(2, 5), rng.randrange(12, 19)
    h, step = rng.randrange(7, 12), rng.randrange(6, 11)
    points = [
        (a, 0),
        (length - a, 0),
        (length, a),
        (length, w - a),
        (length - a, w),
        (a, w),
        (0, w - a),
        (0, a),
        (length - a, a),
        (length - a, w - a),
        (a, w - a),
        (a, a),
    ]
    for p, xy in zip(shape["sketch"]["points"][1:], points, strict=True):
        p["pos"] = list(xy)
    base["extent"]["distance"] = str(h)
    for f, radius in ((core, r), (drill, d)):
        f.update(height=str(h + step), radius=str(radius), base=[x, w - r, 0])
    volume = (
        h * (length * w - (4 - pi) * a * a)
        + step * pi * r * r
        - (h + step) * pi * d * d
    )
    return data, volume


def check_ends(data, body, text):
    # The two sides of the notch meet at the same physical station.
    # A vertex on an unrelated block is a defect even if the integral agrees.
    base, pad, core, _ = features(data)
    px, py = map(Fraction, core["base"][:2])
    arc = Fraction(core["radius"])
    pts = base["sketch"]["points"]
    # Independent projection onto the directed top line of the saved outline.
    ax, ay = map(Fraction, pts[5]["pos"])
    bx, by = map(Fraction, pts[6]["pos"])
    vx, vy = bx - ax, by - ay
    t = ((px - ax) * vx + (py - ay) * vy) / (vx * vx + vy * vy)
    sx, sy = ax + t * vx, ay + t * vy
    assert 0 < t < 1 and (sx - px) ** 2 + (sy - py) ** 2 == arc**2
    station = sx, sy, Fraction(pad["extent"]["distance"])
    check_vertices(body, text, station)


def check_vertices(body, text, station):
    records = text.split("SimpleVertex")[1:]
    assert len(records) == 2
    owners = set()
    for rec in records:
        name = rec.split('"')[1]
        p = next(p for p in body["parents"] if p["id"] == name)
        owners.add(name)
        uvw = re.findall(r"numerator: (\d+), denominator: (\d+)", rec)[:3]
        index = 0
        for size, (a, b) in zip(p["shape"], uvw, strict=True):
            end = Fraction(int(a), int(b))
            assert end in (0, 1)
            index = index * size + (size - 1) * int(end)
        x, y, z, w = p["controls"][index]
        assert tuple(Fraction(t, w) for t in (x, y, z)) == station
    assert len(owners) == 2


def check(exe, data, ref):
    with TemporaryDirectory() as work:
        source, out = Path(work) / "sketch.json", Path(work) / "body"
        source.write_text(json.dumps(data))
        source_before = source.read_bytes()
        p = subprocess.run([exe, source, out], text=True, capture_output=True)
        assert source.read_bytes() == source_before
        if ref is None:
            assert p.returncode and not out.exists(), p
            return
        assert p.returncode == 0, (ref, p.stderr)
        assert read(out / "placed.timeline.json") == data
        assert p.stdout.strip().split("\t")[5:] == ["isolated_simple_vertices", "-"]
        assert (out / "changes.tsv").read_text().count("\n") == 1
        evidence = read(out / "sketch-contacts.json")
        declared = sketch_contacts(source)
        proved = {(e["line"], e["guide"]) for e in evidence if "line" in e}
        assert declared == proved and all(e["exact"] for e in evidence)
        assert len(evidence) == 8 + len(declared)
        body = read(out / "placed.body.json")
        check_ends(data, body, (out / "vertices.txt").read_text())
        assert "partition/" not in json.dumps(body["boundary_regions"])
        for order in (12, 18):
            volume = fsum(integral(parent, order) for parent in body["parents"])
            assert abs(volume / ref - 1) < 1e-10, (volume, ref)


def main(exe, with_guides):
    drawing = read(DRAWING)
    if with_guides:
        guided(drawing)
    expected = 9 * (74 * 46 - (4 - pi) * 16) + 9 * pi * 64 - 18 * pi * 9
    for pose in POSES:
        scale = pose[-1] if len(pose) == 4 else 1
        check(exe, transform(drawing, *pose), expected * scale**3)
        # Through and blind subtractions have no continuation behind the tip.
        for bottom in (0, 3):
            void = transform(drawing, *pose)
            void["script"]["commands"].pop()
            tool = features(void)[-1]
            tool["operation"] = "cut"
            tool["base"][2] = bottom * scale
            check(exe, void, None)
    print("Drawing and uncovered contacts OK", flush=True)
    rng = random.Random(20261230)
    for i in range(50):
        item, ref = station(rng)
        if with_guides:
            guided(item)
        for pose in POSES:
            scale = pose[-1] if len(pose) == 4 else 1
            check(exe, transform(item, *pose), ref * scale**3)
        print(i + 1, "in three frames", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), "--guides" in sys.argv[2:])
