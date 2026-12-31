"""Verify a disk tangent inside a rounded base, including all exposed intervals."""

from copy import deepcopy
from fractions import Fraction as F
import json
from math import atan2, degrees, fsum, pi
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from covered import DRAWING, check_vertices, guided, station
from drawing import features, transform
from replay import integral, read
from same_plan import sketch_contacts
from tangent_profiles import POSES
from webwalls import WallCoverage, difference, dot, verify_walls


def point(row):
    return tuple(F(str(v)) for v in row[:2])


def projection(data):
    outline, base, core, _ = features(data)
    pts = outline["sketch"]["points"]
    a, b = [point(pts[i]["pos"]) for i in (5, 6)]
    center = point(core["base"])
    d = difference(b, a)
    along = dot(difference(center, a), d) / dot(d, d)
    assert 0 < along < 1
    foot = tuple(p + along * v for p, v in zip(a, d))
    radius, left, right = [difference(foot, q) for q in (center, a, b)]
    r2 = dot(radius, radius)
    nominal = F(core["radius"])
    local2 = min(nominal**2, r2, dot(left, left), dot(right, right))
    return (*foot, F(base["extent"]["distance"])), r2, nominal, local2


def check_outline(data, body, radius2):
    outline, base, core, bore = features(data)
    h = F(base["extent"]["distance"])
    height = F(core["height"])
    assert F(bore["height"]) >= height > h > 0
    assert core["base"] == bore["base"] and not core["base"][2]
    delta = WallCoverage()
    supports, lines, corners = {}, {}, {}
    for f, r2, z, sign in (
        (core, radius2, (h, height), -1),
        (bore, F(bore["radius"]) ** 2, (0, height), 1),
    ):
        key = f"feature-{f['id']}"
        supports[key] = point(f["base"]), r2
        delta.add(key, z, 0, 4, sign)
    sk = outline["sketch"]
    for curve in sk["curves"]:
        if curve.get("construction"):
            continue
        key = f"feature-{base['id']}/sketch-{outline['id']}/{curve['id']}"
        a, b = [point(sk["points"][curve[k]]["pos"]) for k in ("a", "b")]
        if curve["type"] == "line":
            lines[key] = (a, b)
            delta.add(key, (0, h), 0, 1, -1)
        else:
            assert curve["type"] == "arc"
            origin = point(sk["points"][curve["c"]]["pos"])
            corners[key] = a, b, origin, (0, h), False
    verify_walls(body, supports, lines, corners, delta)


def check(exe, data, ref, nominal_outline=False):
    with TemporaryDirectory() as root:
        source = Path(root) / "in.json"
        out = Path(root) / "result"
        source.write_text(json.dumps(data))
        frozen = source.read_bytes()
        p = subprocess.run([exe, source, out], text=True, capture_output=True)
        assert source.read_bytes() == frozen
        if ref is None:
            assert p.returncode and not out.exists(), p
            return
        assert p.returncode == 0, (ref, p.stderr)
        assert read(out / "placed.timeline.json") == data
        route, count, kind, bound = p.stdout.strip().split("\t")[3:]
        assert (route, count, kind) == (
            "column_transition",
            "none",
            "isolated_simple_vertices",
        )
        assert (out / "changes.tsv").read_text().count("\n") == 1
        at, r2, r, local = projection(data)
        details = read(out / "sketch-contacts.json")
        records = [item for item in details if "line" in item]
        assert len(records) == 1 and len(details) == 9
        assert {(item["line"], item["guide"]) for item in records} == sketch_contacts(
            source
        )
        _, plate, post, _ = features(data)
        assert records[0]["line_operation"] == f"feature-{plate['id']}"
        assert records[0]["disk_operation"] == f"feature-{post['id']}"
        assert F(records[0]["support_limit_mm2"]) == local / 10**12
        assert records[0]["exact"] == (r2 == r * r)
        if r2 != r * r:
            limit = F(records[0]["radius_bound_mm"])
            assert limit <= F(bound)
            assert 0 < limit**2 <= local / 10**12
            assert (r2 + r * r - limit**2) ** 2 <= 4 * r2 * r * r
        else:
            assert bound == "-" and "radius_bound_mm" not in records[0]
        body = read(out / "placed.body.json")
        check_vertices(body, (out / "vertices.txt").read_text(), at)
        check_outline(data, body, r2)
        for order in (12, 18):
            volume = fsum(integral(parent, order) for parent in body["parents"])
            assert abs(volume / ref - 1) < (1e-6 if nominal_outline else 1e-10), (
                ref,
                volume,
            )
        return (out / "placed.body.json").read_bytes()


def remove_only_relation(exe, item, expected):
    # Keep even the construction circle and its point. A reader that just
    # spots an almost tangent pair must not silently change its radius.
    data = deepcopy(item)
    sketch = features(data)[0]["sketch"]
    link = sketch["constraints"].pop()
    assert link["type"] == "tangent" and sketch["curves"][link["b"]]["construction"]
    with TemporaryDirectory() as root:
        path = Path(root) / "without.json"
        out = Path(root) / "result"
        path.write_text(json.dumps(data))
        frozen = path.read_bytes()
        p = subprocess.run([exe, path, out], text=True, capture_output=True)
        assert path.read_bytes() == frozen
        if p.returncode:
            assert p.returncode == 1 and not out.exists() and expected is None, p
            assert "planar net exceeds selected storage width" in p.stderr, p.stderr
            assert "no line-circle height transition" in p.stderr, p.stderr
            return
        assert read(out / "placed.timeline.json") == data
        records = read(out / "sketch-contacts.json")
        assert len(records) == 8
        assert not any("guide" in r or "radius_bound_mm" in r for r in records)
        if expected is not None:
            assert (out / "placed.body.json").read_bytes() == expected
        else:
            # Leave room for a future construction of the unassisted
            # input. The original, independent disk radius must then hold.
            r = F(features(data)[2]["radius"])
            check_outline(data, read(out / "placed.body.json"), r * r)


def example(shift, pose, data):
    item = transform(data, *pose)
    scale = pose[3] if len(pose) == 4 else 1
    core = features(item)[2]
    core["radius"] = f"{float(core['radius']) + scale * shift:.6f}"
    return guided(item)


def main(exe):
    source = guided(read(DRAWING))
    reference = 9 * (74 * 46 - (4 - pi) * 16) + 9 * pi * 64 - 18 * pi * 9
    for angle in (0, degrees(atan2(3, 4)), 17):
        item = transform(source, angle)
        if angle in (0, 17):
            saved = read(DRAWING.with_name(f"crest_{angle}.json"))
            assert features(saved) == features(item)
            item = saved
        for pose in POSES:
            scale = pose[3] if len(pose) == 4 else 1
            packed = check(
                exe, transform(item, *pose), reference * scale**3, angle == 17
            )
            if pose == (0,):
                remove_only_relation(exe, item, None if angle == 17 else packed)
        print(f"Contact at {angle:g} degrees", flush=True)
    for sign in (-1, 1):
        for pose in POSES:
            check(exe, example(sign * 0.001, pose, read(DRAWING)), None)
            stale = example(sign * 1e-6, pose, read(DRAWING))
            features(stale)[0]["sketch"]["curves"][-1]["r"] += 0.01
            check(exe, stale, None)
    print("Over-budget and stale guides refused", flush=True)
    rng = random.Random(20261230)
    for i in range(50):
        item, ref = station(rng)
        shift = (-1) ** i * 1e-6
        for pose in POSES:
            scale = pose[3] if len(pose) == 4 else 1
            check(exe, example(shift, pose, item), ref * scale**3)
        print(i + 1, "in three frames", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
