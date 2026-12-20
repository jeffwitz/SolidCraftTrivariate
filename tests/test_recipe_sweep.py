"""Independent geometry readback; use SCT_SWEEP_FULL=1 for all seeded cases."""

from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
import json
from math import pi
import os
from pathlib import Path
import random
import subprocess
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/experiments/recipe_hex"))
import annulus as ref  # noqa: E402
from motions import transform, check_records  # noqa: E402
import pocket  # noqa: E402

EXE = ROOT / "target/release/examples/physical-grid-cells"


def uncut(a, b, x, y, h):
    p = ref.plate(a, b, x, y)
    op = p["operations"].pop()
    p["outer"] = {k: op[k] for k in ("nurbs_entities", "id")}
    p["height_mm"] = h
    return p


def moved(p):
    r = deepcopy(p)
    r["height_mm"] *= 2
    for loop in [r["outer"], *r["operations"]]:
        if "nurbs_entities" in loop:
            loop.update(transform(loop, 2))
        else:
            loop["vertices"] = [[11 - 2 * y, 2 * x - 17] for x, y in loop["vertices"]]
        if "z_interval_mm" in loop:
            loop["z_interval_mm"] = [2 * z for z in loop["z_interval_mm"]]
    return r


def generated():
    rng = random.Random(632509)
    for i in range(60):
        a, b = [rng.randrange(3, 6) for _ in range(2)]
        x, y = [rng.randrange(-1, 2) for _ in range(2)]
        h = rng.choice([6, 8, 10, 12, 14])
        if i % 3 == 0:
            yield uncut(a, b, x, y, h), pi * a * b * h
        else:
            p = ref.plate(a, b, x, y)
            f = rng.choice([h / 2, h / 4, 3 * h / 4]) if i % 3 == 1 else 0
            p["height_mm"] = h
            p["operations"][0]["z_interval_mm"] = [f, h]
            yield p, 24**2 * h - pi * a * b * (h - f)


def decode(src, budget=4096, expect=True):
    data = json.dumps(src).encode()
    proc = subprocess.run(
        [EXE, "--recipe", str(budget)], input=data, capture_output=True
    )
    if not expect:
        assert (
            proc.returncode == 3 and not proc.stdout and b"panicked" not in proc.stderr
        ), proc.stderr
        return None
    if proc.returncode:
        raise ValueError(proc.stderr)
    return list(map(json.loads, proc.stdout.splitlines()))


def verify(src, rows, volume):
    faces = defaultdict(list)
    walls = defaultdict(set)
    loops = [src["outer"], *src["operations"]]
    ops = [src["base_operation_id"], *(c["operation_id"] for c in loops[1:])]
    expected = {}
    for op, loop in zip(ops, loops):
        for e in loop.get("nurbs_entities", []):
            expected[op, e["id"]] = (e["knots"][0], e["knots"][-1])
        for key in loop.get("entity_ids", []):
            expected[op, key] = (0, 1)
    v = 0.0
    for r in rows:
        d = tuple(s + 1 for s in r["degree"])
        net = np.array([[Q(h) for h in p] for p in r["controls"]]).reshape(*d, 4)
        assert (net[..., 3] > 0).all() and Q(r["kappa_squared_upper"]) <= 2500
        if not r["layer"]:
            val, *_ = ref.numeric(net, r)
            v += val * sum(a["column"] == r["column"] for a in rows)
        wall = r["wall"]
        if wall:
            k = wall["operation"], wall["entity"]
            walls[k].add(tuple(sorted(map(Q, wall["interval"]))))
        for axis, side in np.ndindex(3, 2):
            f = np.take(net, side * (d[axis] - 1), axis=axis).reshape(-1, 4)
            key = tuple(sorted(map(tuple, f)))
            boundary = (axis == 0 and bool(wall) and side == wall["side"]) or (
                axis == 2
                and (
                    r["layer"] + side in [0, r["layers"]]
                    or (
                        side
                        and r["layer"] + 1 == r["floor"]
                        and not wall
                        and not any(
                            a["column"] == r["column"] and a["layer"] > r["layer"]
                            for a in rows
                        )
                    )
                )
            )
            faces[key].append(bool(boundary))
    assert all(v in ([True], [False, False]) for v in faces.values())
    assert set(walls) == set(expected)
    for k, bounds in expected.items():
        pairs = sorted(walls[k])
        assert (pairs[0][0], pairs[-1][1]) == bounds
        assert all(a[1] == b[0] for a, b in zip(pairs, pairs[1:]))
    np.testing.assert_allclose(v, volume, rtol=1.0e-10)


@unittest.skipUnless(EXE.exists(), "build physical-grid-cells")
class Sweep(unittest.TestCase):
    def test_seed(self):
        for i, (p, v) in enumerate(generated()):
            if i >= 3 and os.getenv("SCT_SWEEP_FULL") != "1":
                break
            with self.subTest(i=i):
                verify(p, decode(p), v)

    def test_named(self):
        for _, p, e in [*ref.known(), *pocket.known()]:
            h = p["height_mm"]
            op = p["operations"][0]
            f = op["z_interval_mm"][0]
            v = float(ref.area(p["outer"])) * h - (h - f) * (
                16 * pi if e else float(ref.area(op))
            )
            with self.subTest(id=op["id"], floor=f):
                self.check(p, v)
        self.check(uncut(5, 5, 20, 20, 36), 900 * pi)
        self.check(
            json.loads(
                (
                    ROOT / "tests/references/embedded_perforated_plate.recipe.json"
                ).read_bytes()
            ),
            12 * (1600 - 25 * pi),
        )
        p = ref.plate(3, 3, 0, 0)
        p["operations"] = []
        p["height_mm"] = 7.2
        self.check(p, 24**2 * 7.2)

    def check(self, p, v):
        rows = decode(p)
        verify(p, rows, v)
        other = decode(moved(p))
        check_records(
            [dict(r, cell=r["column"]) for r in rows],
            [dict(r, cell=r["column"]) for r in other],
            2,
        )
        decode(p, len(rows) - 1, False)
        self.assertEqual(rows, decode(p))

    def test_refusals(self):
        p = ref.plate(3, 4, 0, 0)
        for z in [[-2, 8], [0, 7], [1.12, 8], [8, 8]]:
            t = deepcopy(p)
            t["operations"][0]["z_interval_mm"] = z
            decode(t, expect=False)
        for k, v in [
            ("operations", p["operations"] * 2),
            ("edits", []),
            ("height_mm", 0),
        ]:
            decode(dict(p, **{k: v}), expect=False)
        decode(ref.plate(4, 4, 8, 0), expect=False)
        for t in (p, uncut(4, 4, 0, 0, 9)):
            a = t["outer"]["nurbs_entities"]
            a[1]["id"] = a[0]["id"]
            decode(t, expect=False)
            a[1]["id"] = "repaired"
            # Polygon helper shares a list at the common endpoint. Moving
            # both copies leaves a valid closed loop, not an open cycle.
            a[1]["controls"][0] = a[1]["controls"][0].copy()
            a[1]["controls"][0][0] += 1
            decode(t, expect=False)
        decode(
            json.loads(
                (ROOT / "docs/results/tutorial-pocket/feature.json").read_bytes()
            ),
            expect=False,
        )
