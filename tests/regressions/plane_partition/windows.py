"""A through window inside a tangent web.

Validate the complete oriented side boundary independently of STEP
Booleans. Check the original profile against a separate area formula.
"""

from fractions import Fraction
from math import fsum, pi
from pathlib import Path
import csv
import json
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import integral, read
from drawing import features, transform
from guided import reference
from same_plan import sketch_contacts
from tangent_profiles import POSES
from webwalls import compare_walls

HERE = Path(__file__).parent / "guided"


def model(family):
    return read(HERE / f"{family}.json")


def window_area(length, width, radius):
    return length * width - (4 - pi) * radius**2


def oriented(source, angle):
    center = features(source)[0]["base"][:2]
    return transform(transform(source, 0, *(-v for v in center)), angle, *center)


def variations():
    rng = random.Random(20261230)
    for i in range(50):
        key = ("equal_window", "eye_window")[i % 2]
        data = model(key)
        eye, _, web, other, bore, drill, aperture, cut = features(data)
        h = rng.randrange(9, 15)
        H = rng.randrange(36, 45)
        for f in (eye, other, bore, drill):
            f["height"] = str(H)
        web["extent"]["distance"] = str(h)
        cut["extent"]["distance"] = str(H)
        # Disjoint from both eyes and from the two line supports.
        x = rng.randrange(51, 56)
        y = rng.randrange(-18, -12)
        length, width, r = (
            rng.randrange(21, 28),
            rng.randrange(14, 19),
            rng.randrange(3, 6),
        )
        a, b = x + length, y + width
        coords = [
            (x + r, y),
            (a - r, y),
            (a, y + r),
            (a, b - r),
            (a - r, b),
            (x + r, b),
            (x, b - r),
            (x, y + r),
            (a - r, y + r),
            (a - r, b - r),
            (x + r, b - r),
            (x + r, y + r),
        ]
        for point, pair in zip(aperture["sketch"]["points"][1:], coords, strict=True):
            point["pos"] = list(pair)
        ref = reference(data) - h * window_area(length, width, r)
        yield key, data, ref


def verify(binary, data, ref):
    with TemporaryDirectory() as work:
        source, out = Path(work) / "in.json", Path(work) / "result"
        source.write_text(json.dumps(data))
        saved = source.read_bytes()
        run = subprocess.run([binary, source, out], text=True, capture_output=True)
        assert not run.returncode, run.stderr
        assert saved == source.read_bytes()
        assert read(out / "placed.timeline.json") == data
        body = read(out / "placed.body.json")
        with (out / "changes.tsv").open() as f:
            moves = list(csv.DictReader(f, delimiter="\t"))
        for item in moves:
            x, y, a, b, local = (
                Fraction(item[k]) for k in ("x", "y", "X", "Y", "local_mm2")
            )
            assert 0 < ((x - a) ** 2 + (y - b) ** 2) * 10**12 <= local
        rows = read(out / "sketch-contacts.json")
        guides = {(r["line"], r["guide"]) for r in rows if "line" in r}
        assert guides == sketch_contacts(source) and len(guides) == 4
        assert len(rows) == 12
        compare_walls(features(data), moves, body)
        for n in (12, 18):
            volume = fsum(integral(p, n) for p in body["parents"])
            assert abs(volume / ref - 1) < 1e-9, (volume, ref)


def stale_guide(binary, name):
    # The finite profile has not moved. A guide that now names an
    # incompatible circle must not silently change its supporting wall.
    data = model(name)
    curves = features(data)[1]["sketch"]["curves"]
    guide = next(c for c in curves if c["type"] == "circle" and c["construction"])
    guide["r"] *= 1.001
    with TemporaryDirectory() as work:
        source, out = Path(work) / "in.json", Path(work) / "result"
        source.write_text(json.dumps(data))
        saved = source.read_bytes()
        run = subprocess.run([binary, source, out], text=True, capture_output=True)
        assert run.returncode and "declared tangency disagrees" in run.stderr, run
        assert saved == source.read_bytes() and not out.exists()


def main(binary):
    for name in ("equal_window", "eye_window"):
        stale_guide(binary, name)
        for angle in (0, 17, 90):
            data = oriented(model(name), angle)
            ref = reference(data) - 12 * window_area(24, 16, 4)
            verify(binary, data, ref)
            print(name, angle, "OK", flush=True)
    for n, (key, data, ref) in enumerate(variations(), 1):
        for frame in POSES:
            scale = frame[-1] if len(frame) == 4 else 1
            verify(binary, transform(data, *frame), ref * scale**3)
        print(n, key, "in three frames", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
