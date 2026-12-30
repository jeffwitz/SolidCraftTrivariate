"""Round-trip exported sketch points through the CAD host, planner and OCCT.

The independent drawing for the four nominal quadrants fixes each chord
and obtains the centre by a quarter turn. It never uses the fitted centre
or control net of the native code. Keep the unmodified host volume too.
"""

from pathlib import Path
from decimal import Decimal
from fractions import Fraction
import argparse
import json
import math
from random import Random
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmarks/fem-reference-parts"))
from designs import cli, timeline  # noqa: E402


def cases():
    for a in [0, 17, 31.42, 123.4, -7.75, 90]:
        yield (74, 46), 4, a, (3.8, 12.875), 9
    rng = Random(154201)
    for _ in range(50):
        size = (rng.randrange(100, 260) / 2, rng.randrange(88, 174) / 2)
        r = rng.randrange(7, 22) / 2
        angle = rng.randint(-36000, 36000) / 100
        shift = tuple(rng.randint(-3500, 3500) / 100 for _ in range(2))
        yield size, r, angle, shift, rng.randint(8, 50) / 2


def profile(size, r, angle, shift, depth):
    x, y = size
    sin, cos = math.sin(math.radians(angle)), math.cos(math.radians(angle))
    perimeter = [
        (r, 0),
        (x - r, 0),
        (x, r),
        (x, y - r),
        (x - r, y),
        (r, y),
        (0, y - r),
        (0, r),
    ]
    centers = [(x - r, r), (x - r, y - r), (r, y - r), (r, r)]
    pts = [dict(id="origin", pos=[0.0, 0.0], fixed=True)]
    for i, (u, v) in enumerate(perimeter + centers):
        xy = [
            round(shift[0] + cos * u - sin * v, 6),
            round(shift[1] + sin * u + cos * v, 6),
        ]
        pts.append(dict(id=f"p{i + 1}", pos=xy, fixed=False))
    curves = []
    for i in range(len(perimeter)):
        item = dict(
            type="line",
            a=i + 1,
            b=(i + 1) % len(perimeter) + 1,
            construction=False,
            id=f"e{i}",
        )
        if i % 2 == 1:
            item.update(type="arc", c=9 + i // 2)
        curves.append(item)
    sketch = dict(
        type="sketch",
        name="F1",
        id=1,
        suppressed=False,
        plane=dict(type="origin", name="XY"),
        sketch=dict(points=pts, curves=curves, constraints=[], counters={}),
    )
    extrude = dict(
        type="extrude",
        name="F2",
        id=2,
        suppressed=False,
        sketch=1,
        body_names=["Body1"],
        param_names=["height"],
        operation="new_body",
        profiles=dict(type="all"),
        extent=dict(
            convention="total_distance", direction="positive", distance=str(depth)
        ),
    )
    return dict(
        commands=[
            dict(command="timeline.add", params=dict(feature=f))
            for f in [sketch, extrude]
        ]
    )


def save(script, root):
    root.mkdir()
    path = root / "draw.json"
    path.write_text(json.dumps(script, default=float))
    doc = root / "drawing.sc"
    cli(path, "--save", doc, "--results")
    summary = cli("--in", doc)
    assert summary["body_count"] == 1 and summary["bodies"][0]["closed"]
    return doc, summary["bodies"][0]["volume_mm3"]


def independent(record):
    script = json.loads(record, parse_float=Decimal)["script"]
    feature = script["commands"][0]["params"]["feature"]
    s = feature["sketch"]
    p = s["points"]
    changed = False
    for curve in s["curves"]:
        if curve["type"] != "arc":
            continue
        a, b, o = (p[curve[k]]["pos"] for k in "abc")
        r1, r2 = (sum((t[i] - o[i]) ** 2 for i in range(2)) for t in (a, b))
        if r1 != r2:
            u, v = b[0] - a[0], b[1] - a[1]
            p[curve["c"]]["pos"] = [(a[0] + b[0] - v) / 2, (a[1] + b[1] + u) / 2]
            changed = True
    area = 0.0
    for curve in s["curves"]:
        a, b = (complex(*p[curve[k]]["pos"]) for k in "ab")
        area += (a.conjugate() * b).imag / 2
        if curve["type"] == "arc":
            o = complex(*p[curve["c"]]["pos"])
            v = (a - o).conjugate() * (b - o)
            theta = math.atan2(v.imag, v.real) % math.tau
            area += abs(o - a) ** 2 * (theta - math.sin(theta)) / 2
    return script, area, changed


def run(root, pose, replay, compare):
    doc, original = save(profile(*pose), root / "raw")
    inspect = root / "export.json"
    inspect.write_text(
        json.dumps(dict(commands=[dict(command="timeline.export_script", params={})]))
    )
    raw = json.dumps(timeline(doc, inspect))
    source = root / "source.json"
    source.write_text(raw)
    result = subprocess.run(
        [replay, source, root / "placed"],
        check=True,
        text=True,
        capture_output=True,
        timeout=120,
    )
    count, interfaces, _, route, finish, _, bound = result.stdout.strip().split("\t")
    assert (
        route == "columns"
        and finish == "none"
        and int(interfaces) > 0
        and int(count) > 0
    )
    assert (root / "placed/placed.timeline.json").read_text() == raw
    script, area, changed = independent(raw)
    if changed:
        assert 0 < float(Fraction(bound)) <= (pose[1] + 2e-6) * 1e-6
    else:
        assert bound == "-"
    corrected, reference = save(script, root / "reference")
    assert math.isclose(reference, area * pose[-1], rel_tol=1e-10)
    cli("--in", corrected, "--out", root / "reference.step")
    material = json.loads(
        subprocess.check_output(
            [compare, root / "reference.step", root / "placed/placed.step"],
            text=True,
            timeout=120,
        )
    )
    assert material["missing"] == material["extra"] == 0
    assert math.isclose(material["native"], reference, rel_tol=1e-8)
    assert math.isclose(material["native"], original, rel_tol=1e-8)
    return dict(
        pose=pose,
        original=original,
        reference=reference,
        bound=bound,
        blocks=int(count),
        interfaces=int(interfaces),
        **material,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("material", type=Path)
    args = parser.parse_args()
    for pose in cases():
        with tempfile.TemporaryDirectory() as work:
            print(
                json.dumps(
                    run(
                        Path(work), pose, args.replay.resolve(), args.material.resolve()
                    )
                ),
                flush=True,
            )


if __name__ == "__main__":
    main()
