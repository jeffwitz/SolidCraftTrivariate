"""A saved closing direction may lose digits while both radii stay equal.

The exact centre must be on the chord bisector and on the line normal
to the saved straight segment. Check the rational circle identity for
the whole boundary and compare its area using the circular segment.
"""

from fractions import Fraction as F
from math import atan2, sin
from pathlib import Path
import random
import sys

from tangent_profiles import POSES, features, profile, replay, transform
from webwalls import difference, dot, lateral, on_circle, xy


def check_arc(source, body):
    sketch = features(source)[0]["sketch"]
    p = [tuple(F(str(v)) for v in x["pos"]) for x in sketch["points"]]
    a, b, d, nominal = (p[i] for i in (1, 2, 4, 5))
    assert dot(difference(nominal, a), difference(nominal, a)) == dot(
        difference(nominal, b), difference(nominal, b)
    )
    x, y = difference(d, a)
    normal = (-y, x)
    chord = difference(b, a)
    t = dot(chord, chord) / (2 * dot(chord, normal))
    center = tuple(a[i] + normal[i] * t for i in range(2))
    assert center != nominal
    radius2 = dot(normal, normal) * t**2
    parents = {v["id"]: v for v in body["parents"]}
    ends = set()
    for patch in body["boundary_regions"]:
        face = patch["region"]
        if face["axis"] == 2 or not patch["lineage"]["sketch_entity_id"].endswith(
            "/l1"
        ):
            continue
        for arc, _ in lateral(parents[face["parent"]], face):
            on_circle(arc, center, radius2)
            ends.update(map(xy, (arc[0], arc[-1])))
    assert {a, b} <= ends


def main(exe):
    rng = random.Random(20261230)
    for i in range(50):
        length, r, h = rng.randrange(39, 68), rng.randrange(7, 12), rng.randrange(5, 19)
        drift = rng.choice([-1, 1]) * rng.randrange(1, 4) * 1e-6
        data = profile("rail", length, r, 0, h)
        features(data)[0]["sketch"]["points"][4]["pos"][1] = round(drift, 6)
        angle = 2 * atan2(length - drift, length + drift)
        radius2 = r * r * (length * length + drift * drift) / (length - drift) ** 2
        area = length * (r - drift / 2) - (r * r + radius2 * (angle - sin(angle))) / 2
        for pose in POSES:
            scale = pose[-1] if len(pose) == 4 else 1
            drawing = transform(data, *pose)
            body = replay(exe, drawing, h * area * scale**3, True)
            check_arc(drawing, body)
        if i % 10 == 9:
            print(i + 1, "checked at three placements", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
