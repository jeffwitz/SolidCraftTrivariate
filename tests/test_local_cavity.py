"""Local insertions into a real compiled plate; no global repartition fallback."""

from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from fractions import Fraction as Q
import json
from math import pi
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest
import numpy as np
import test_local_rim as g

FULL = os.getenv("SCT_CAVITY_FULL") == "1"


def change(before, cmd, value, **kw):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "edit.json"
        f.write_text(json.dumps(value))
        return g.native(before, cmd, f, **kw)


def plate(a, b, x, y, f, h=8):
    p = g.geo.ref.plate(a, b, x, y)
    p["height_mm"] = h
    p["operations"][0]["z_interval_mm"] = [f, h]
    return p


def parts(p):
    return g.native(dict(p, operations=[]), "compile", "local"), p["operations"][0]


def fixed(old, new):
    assert new["uuid"] == old["uuid"]
    before, after = old["body"], new["body"]
    kept = {
        a["region"]["parent"]
        for a in before["boundary_regions"]
        if a["lineage"]["role"] == "lateral"
    }
    assert kept and len(kept) < len(before["parents"])
    parents = {a["id"]: a for a in after["parents"]}
    for p in before["parents"]:
        if p["id"] in kept:
            assert parents[p["id"]] == p
        else:
            assert p["id"] not in parents
    for k in ("boundary_regions", "interfaces"):

        def preserved(row):
            sides = ("first", "second") if k == "interfaces" else ("region",)
            return all(row[s]["parent"] in kept for s in sides)

        for a, b in [(before, after), (after, before)]:
            assert all(row in b[k] for row in a[k] if preserved(row))
    return kept


def verify(p, v):
    stock, cut = parts(p)
    end = change(stock, "insert", cut)
    frozen = fixed(stock, end)
    assert end["section"]["base"] == p
    f, h = cut["z_interval_mm"]
    # The full sides of the protected parents are joined to just one
    # neighbour each, not sliced on a newly propagated floor plane.
    links = []
    for link in end["body"]["interfaces"]:
        a, b = link["first"], link["second"]
        if (a["parent"] in frozen) != (b["parent"] in frozen):
            links.append(link)
            for side in (a, b):
                assert side["domain"] == [[[0, 1], [1, 1]]] * 2
    assert len(links) == len(frozen)
    regions = end["body"]["boundary_regions"]
    floor = [
        a["region"]["parent"] for a in regions if a["lineage"]["role"] == "pocket_floor"
    ]
    assert bool(floor) == bool(f)
    parents = {row["id"]: row for row in end["body"]["parents"]}
    for name in floor:
        a = g.cube(parents[name])[:, :, -1]
        assert np.all(a[..., 2] * Q(f).denominator == a[..., 3] * Q(f).numerator)
    for a in regions:
        if a["lineage"]["role"] in ("pocket_wall", "through_wall"):
            assert a["lineage"]["operation_id"] == cut["operation_id"]
            assert a["feature"] == "feature/" + cut["id"] + "/wall"
    np.testing.assert_allclose(g.integrate(end["body"]), v, rtol=1.0e-10)
    return end


def generated():
    rng = random.Random(741620)
    for i in range(64):
        a, b = [rng.choice([1, 2]) for _ in range(2)]
        x, y = [rng.choice([-1, 0, 1]) for _ in range(2)]
        h = rng.choice([8, 10, 12, 14])
        f = rng.choice([1.5, 3.5, h - 1.5]) if i % 2 else 0
        yield i, plate(a, b, x, y, f, h), 576 * h - pi * a * b * (h - f)


def case(item):
    i, p, v = item
    try:
        a = verify(p, v)
        b = verify(g.geo.moved(p), v * 8)
        g.moved_equal(a, b)
    except Exception as e:
        raise AssertionError((i, p, e)) from e
    return i


@unittest.skipUnless(g.EXE.exists(), "build native examples")
class Insert(unittest.TestCase):
    def test_seeded(self):
        cases = [i for i in generated() if FULL or i[0] < 4]
        if FULL:
            self.assertGreaterEqual(len({json.dumps(p) for _, p, _ in cases}), 50)
        with ThreadPoolExecutor(max_workers=3) as pool:
            self.assertEqual(list(pool.map(case, cases)), list(range(len(cases))))

    def test_rejection(self):
        p = plate(2, 2, 0, 0, 1.5)
        stock, cut = parts(p)
        end = change(stock, "insert", cut)
        change(end, "insert", cut, refuse=b"second cavity")
        for zs in ([-1, 8], [0, 7], [8, 8]):
            change(stock, "insert", dict(cut, z_interval_mm=zs), refuse=b"")
        change(
            stock,
            "insert",
            plate(5, 5, 0, 0, 0)["operations"][0],
            refuse=b"not inside stock",
        )
        change(end, "recut", dict(p, height_mm=9), refuse=b"protected stock")
        change(
            end,
            "recut",
            dict(p, operations=[dict(cut, id="renamed")]),
            refuse=b"cut identity",
        )
        g.native(end, "uncut", "wrong", refuse=b"unknown local cut")
        for key in ["context", "clock", "op"]:
            bad = deepcopy(end)
            if key == "context":
                bad["context"] = stock["context"]
            if key == "clock":
                bad["body"]["parents"][0]["knots"][2][3] = [1, 8]
            if key == "op":
                bad["section"]["base"]["operations"][0]["z_interval_mm"][0] = 2
            g.native(bad, "step", refuse=b"")
        self.assertEqual(g.native(end, "uncut", "bore"), stock)


def independent_step(feature, volume):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "pocket.step"
        f.write_bytes(g.native(feature, "step"))
        if g.OCCT:
            mass = np.fromstring(
                subprocess.check_output([g.OCCT, f], text=True), sep=" "
            )
            np.testing.assert_allclose(mass[0], volume, rtol=1.0e-8)


def named():
    for r, f, op in [
        (4, 0, None),
        (4, 1.5, None),
        (3, 1.5, None),
        (3, 1.5, "chamfer"),
        (3, 1.5, "fillet"),
        (3, 6.5, "fillet"),
    ]:
        p = plate(r, r, 0, 0, f)
        v, a = (
            g.expected(p, r, 576, op, 0.5)
            if op
            else (576 * 8 - pi * r * r * (8 - f), 576 - pi * r * r)
        )
        yield p, r, f, op, v, a


def evaluate(p, op, k):
    stock, cut = parts(p)
    opening = change(stock, "insert", cut)
    fixed(stock, opening)
    if not op:
        return opening
    end = g.treat(opening, op, k, 2)
    fixed(stock, end)
    g.local(opening, end, op)
    assert g.native(end, "unrim", "bore") == opening
    g.native(end, "uncut", "bore", refuse=b"untreated local cavity")
    return end


@unittest.skipUnless(g.EXE.exists(), "build compiled_sweep")
class Mechanics(unittest.TestCase):
    def test_composed_locality(self):
        for p, r, f, op, v, _ in named():
            with self.subTest(radius=r, floor=f, operation=op):
                start = evaluate(p, op, 1)
                np.testing.assert_allclose(g.integrate(start["body"]), v, rtol=1.0e-9)
                if r == 4:
                    for action in ["chamfer", "fillet"]:
                        g.treat(start, action, 1, 2, refuse=b"exceeds local support")
                if FULL:
                    moved = evaluate(g.geo.moved(p), op, 2)
                    g.moved_equal(start, moved)
                    independent_step(start, v)
                    independent_step(moved, 8 * v)

    def test_edited_floor_target(self):
        start = plate(3, 3, 0, 0, 1.5)
        edits = [plate(3, 3, 0, 0, 6.5), plate(3, 3, 0, 0, 0), start]
        v = initial = evaluate(start, "fillet", 1)
        for p in edits:
            v = change(v, "recut", p)
            self.assertEqual(v, evaluate(p, "fillet", 1))
        self.assertEqual(v, initial)
        # A protected face is unchanged for the whole edit, not just at
        # the initial and final depths. Also change the physical footprint.
        changed = plate(2, 1, -1, 0, 3.5)
        v = g.native(v, "unrim", "bore")
        self.assertEqual(change(v, "recut", changed), evaluate(changed, None, 1))
        g.treat(evaluate(changed, None, 1), "fillet", refuse=b"needs a rational circle")

    @unittest.skipUnless(FULL, "full mechanics suite")
    def test_field_and_force(self):
        import test_rim_field as m

        task = json.loads(m.JOB.read_bytes())
        for p, r, f, op, v, a in named():
            with self.subTest(radius=r, floor=f, operation=op):
                end = evaluate(p, op, 1)
                raw = json.dumps(end).encode()
                s = m.driver.prepare(raw, task, m.CERTIFIER)
                self.assertIsInstance(s, m.vol.Volume)
                self.assertEqual(
                    len(m.vol.exterior(end["body"])) + 2 * s.rough, 6 * len(s.rows)
                )
                for row in s.rows:
                    self.assertGreater(Q(row["det_lower"]), 0)
                    self.assertLessEqual(Q(row["kappa_squared_upper"]), 50**2)
                m.patch_test(s, task["material"])
                values = []
                for order in (8, 12):
                    _, result = m.solver.solve(
                        s,
                        task["material"],
                        order,
                        lambda xy: np.array([0.0, 0.0, -1.0]),
                    )
                    m.balance(result, v, a)
                    values.append(result["strain_energy_n_mm"])
                    print("local", r, f, op, len(s.rows), order, result, flush=True)
                np.testing.assert_allclose(*values, rtol=1.0e-5)
