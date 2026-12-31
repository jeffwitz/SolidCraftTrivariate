"""Run sketch tangent profiles through the common native command.

The signed area is a rectangle minus one or two quarter circles. The
turned exports have host-rounded arc coordinates. Their declared budget
and the analytic geometry are independently checked.
"""
import json
from math import fsum, pi
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import integral, read
from drawing import features, transform

HERE = Path(__file__).resolve().parent / "guided"
SHAPES = ("rail", "twins", "biarc")
POSES = ((0,), (90, 8, 41, 2), (-90, -15, 23, 3))


def profile(key, length, radius, second, depth):
    data = read(HERE / f"{key}_0.json")
    sketch, extrusion = features(data)
    outline = [(0, 0), (radius, radius)]
    if key == "twins":
        outline.extend([(length - radius, radius), (length, 0)])
    elif key == "biarc":
        outline.extend([(length, radius), (length, -second), (second, -second)])
    else:
        outline.extend([(length, radius), (length, 0)])
    outline.append((0, radius))
    if key == "twins":
        outline.append((length, radius))
    if key == "biarc":
        outline.append((0, -second))
    for p, xy in zip(sketch["sketch"]["points"][1:], outline, strict=True):
        p["pos"] = list(xy)
    extrusion["extent"]["distance"] = str(depth)
    return data


def volume(key, length=43, radius=9, second=6, depth=12):
    width = radius + (second if key == "biarc" else 0)
    cut = radius**2
    if key == "twins":
        cut += radius**2
    if key == "biarc":
        cut += second**2
    return depth * (length * width - pi / 4 * cut)


def replay(exe, data, ref, bounded):
    with TemporaryDirectory() as work:
        source, out = Path(work) / "sketch.json", Path(work) / "body"
        source.write_text(json.dumps(data))
        result = subprocess.run([exe, source, out], capture_output=True, text=True)
        if ref is None:
            assert result.returncode and not out.exists(), result
            return
        assert result.returncode == 0, (ref, result.stderr)
        assert read(out / "placed.timeline.json") == data
        columns = result.stdout.strip().split("\t")
        assert columns[5] == "simple_contact_rails", columns
        assert (columns[6] != "-") == bounded, columns
        assert (out / "changes.tsv").read_text().count("\n") == 1
        assert (out / "rails.txt").read_text() not in ("", "[]")
        s, op = features(data)
        sketch = s["sketch"]
        prefix = f"feature-{op['id']}/sketch-{s['id']}/"
        expected = {
            tuple(sorted(prefix + sketch["curves"][item[k]]["id"] for k in ("a", "b")))
            for item in sketch["constraints"] if item["type"] == "tangent"
        }
        pairs = read(out / "sketch-contacts.json")
        assert {(d["first"], d["second"]) for d in pairs} == expected
        assert all(d["closing"] and d["exact"] for d in pairs)
        body = read(out / "placed.body.json")
        vols = [fsum(integral(p, n) for p in body["parents"]) for n in (14, 22)]
        assert abs(vols[0] - vols[1]) < ref * 1e-10, vols
        assert abs(vols[1] / ref - 1) < (1e-6 if bounded else 1e-10), (vols, ref)
        return body


def main(exe):
    for key in SHAPES:
        for rounded in (False, True):
            item = read(HERE / f"{key}_{17 if rounded else 0}.json")
            for pose in POSES:
                scale = pose[-1] if len(pose) == 4 else 1
                replay(exe, transform(item, *pose), volume(key) * scale**3, rounded)
        print(key, "exact and host-rounded", flush=True)
    rng = random.Random(20261231)
    for i in range(50):
        key = SHAPES[i % len(SHAPES)]
        dims = (rng.randrange(41, 60), rng.randrange(8, 12),
                rng.randrange(5, 9), rng.randrange(8, 19))
        data = profile(key, *dims)
        for pose in POSES:
            scale = pose[-1] if len(pose) == 4 else 1
            replay(exe, transform(data, *pose), volume(key, *dims) * scale**3, False)
    print("50 additional profiles in three frames")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
