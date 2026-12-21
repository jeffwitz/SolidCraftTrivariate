"""Rounded-stock oracle without bores; coupled native/THB crossing check."""

from dataclasses import replace
from itertools import product
import json
from math import fsum, pi
import os
from pathlib import Path
from random import Random
import subprocess
import tempfile
import unittest

import numpy as np

from src.exact.bernstein import Q
from src.exact.box_bounds import certify
from src.nurbs_body.compiled import assemble
from src.nurbs_body.patch_step import step
from crossing import side, slab
from cross_native import (
    base_guide,
    compile_edit,
    compile_native,
    definition,
    encode,
    revise,
    source,
)
from facecheck import Incidence
from layout import ordinary, sections
from oracle import measure
from profiles import Input
from test_cross_native import fixture, moved, pack


def generated(rng):
    g = Q(rng.randrange(100, 1600), 100)
    ratio = Q(rng.choice([rng.randrange(55, 100), rng.randrange(101, 121)]), 100)
    d = g * Q(rng.randrange(14, 24), 100)
    x, y = [Q(rng.randrange(-200, 200)) for _ in range(2)]
    u, v, h = [g * Q(rng.randrange(46, 60), 10) for _ in range(3)]
    return Input((x, x + u, y, y + v, h), y + 3 * v / 7, g * ratio, d, (), (), g)


def rectangular(s):
    """Independent regular station plan. Two miters at each end, no bore."""
    x, X, y, Y, h = s.bounds
    g, d = s.guide, s.depth
    lines = [y, y + d, y + g, s.floor, Y - g, Y - d, Y]
    levels = [Q(0), h - 2 * g, h - g, h - g / 2, h]
    xs = [x + g, (3 * x + 2 * X) / 5, X - g]
    for i, (a, b) in enumerate(zip(xs, xs[1:])):

        def lanes(stops, zones):
            return [
                ordinary(a, b, np.array([lo, lo]), np.array([r, r]), zone)
                for lo, r, zone in zip(stops[:-1], stops[1:], zones, strict=True)
            ]

        ys = lanes(lines, ["rim0", "rim0", "low", "rear", "rim1", "rim1"])
        zs = lanes(levels, ["low", "high", "rim1", "rim1"])
        if not i:
            yield from side(s, 0, a, ys, zs)
        yield from slab(s, i, a, b, ys, zs, False)
    yield from side(s, 1, b, ys, zs)


def volume(s):
    # Horizontal slices a distance t above the circle centre have
    # dimensions (a+2 sqrt(r²-t²)) by (b+2 sqrt(r²-t²)).
    x, X, y, Y, h = s.bounds
    w, length, r = X - x, Y - y, s.radius
    a, b = w - 2 * r, length - 2 * r
    return (
        float(w * length * (h - r) + a * b * r + 8 * r**3 / 3)
        + pi * float((a + b) * r * r) / 2
    )


def vertices(bs):
    return {
        tuple(c.net[i, j, k, :3]) for c in bs for i, j, k in product((0, -1), repeat=3)
    }


def proof(bs):
    inc = Incidence()
    v = []
    for b in bs:
        inc.add(b)
        result = certify(b.net)
        assert result[0] > 0 and result[1] <= 50**2
        v.append(measure(b.net, result)[0])
    inc.close()
    return fsum(v), inc.links


def cylinder(s, blocks):
    # The outer arc is a homogeneous quadric. Check each whole polynomial
    # restriction on an unisolvent tensor grid, not just its end points.
    from src.exact.bernstein import value

    x, X, y, Y, h = s.bounds
    for b in blocks:
        for face, kind in b.boundary.items():
            if kind != "round":
                continue
            axis, hi = face
            f = b.net.take(-hi, axis=axis)
            direction = 0 if b.key[0] == "rim-x" else 1
            low, high = ((x, X), (y, Y))[direction]
            c = (
                low + s.radius
                if f[0, 0, direction] < (low + high) / 2
                else high - s.radius
            )

            def grid(n):
                return [Q(i, 2 * n) for i in range(2 * n + 1)]

            for u in grid(len(f) - 1):
                strip = value(f, u)
                for v in grid(len(strip) - 1):
                    q = value(strip, v)
                    assert (q[direction] - c * q[3]) ** 2 + (
                        q[2] - (h - s.radius) * q[3]
                    ) ** 2 == (s.radius * q[3]) ** 2


def cold_equivalence(test, before, after):
    from assembly_store import store
    from elastic import assemble
    from maps import affine_control, transforms
    from space import Mesh, Space

    left, right = [Space(Mesh(bs), [0] * len(bs)) for bs in (before, after)]
    x, y = affine_control(left), affine_control(right)
    unchanged = same_inputs = 0
    for i, (a, b) in enumerate(zip(left.mesh.nets, right.mesh.nets, strict=True)):
        if not np.array_equal(a, b):
            continue
        unchanged += 1
        _, ids, u = next(transforms(left, i))
        _, jds, v = next(transforms(right, i))
        np.testing.assert_array_equal(ids, jds)
        if np.array_equal(u, v) and np.array_equal(x[ids], y[jds]):
            same_inputs += 1
    test.assertGreater(unchanged, same_inputs)
    with tempfile.TemporaryDirectory() as work:
        with store(Path(work)) as cache:
            assemble(left, 4, cache=cache)
        with store(Path(work)) as cache:
            k, f, audit = assemble(right, 4, cache=cache)
    hits = audit.pop("reuse")
    test.assertTrue(hits["graph"] and hits["scatter"])
    test.assertFalse(hits["stiffness"])
    test.assertEqual(hits["products"], same_inputs)
    test.assertEqual(hits["integrated"], len(before) - same_inputs)
    test.assertTrue(hits["traces"] and hits["loaded"])
    ref, force, fresh = assemble(right, 4)
    test.assertEqual(audit, fresh)
    for a, b in [
        (k.indptr, ref.indptr),
        (k.indices, ref.indices),
        (k.data, ref.data),
        (f, force),
    ]:
        test.assertTrue(np.array_equal(a, b))


class Protected(unittest.TestCase):
    def test_seeded(self):
        rng = Random(24721)
        for i in range(50):
            s = generated(rng)
            before = list(rectangular(replace(s, radius=s.guide)))
            after = list(rectangular(s))
            cylinder(s, after)
            pts = vertices(after)
            x, X, y, Y, h = s.bounds
            for u, sx in ((x, 1), (X, -1)):
                for v, sy in ((y, 1), (Y, -1)):
                    for q in (s.radius, 3 * s.radius / 5):
                        self.assertIn((u + sx * q, v + sy * q, h - q), pts)
                    self.assertIn((u + sx * s.guide, v + sy * s.guide, 0), pts)
            _, links = proof(before)
            for cells, scale in ((after, 1), (moved(after), 8)):
                total, graph = proof(cells)
                self.assertEqual(graph, links)
                self.assertAlmostEqual(total * scale / volume(s), 1, places=11)
            for a, b in zip(before, after, strict=True):
                self.assertEqual(
                    (a.key, a.boundary, a.net.shape), (b.key, b.boundary, b.net.shape)
                )
                if "base" in a.boundary.values():
                    np.testing.assert_array_equal(a.net, b.net)

    def test_guides(self):
        s = generated(Random(59))

        def label(*args):
            return dict(feature="shell", lineage={"role": "lateral"}, metadata={})

        bs = list(rectangular(s))

        def tag(i, axis, high):
            if bs[i].boundary[axis, high] == "base":
                return source({"outer": {"id": "plate"}}, ("base", "make"))
            return label()

        body, _ = assemble(bs, lambda c: c.key[0], lambda c: str(c.key), tag)
        self.assertEqual(base_guide(body, s), s.guide)
        snapshot = encode(body)
        for bad in (
            replace(s, depth=s.depth + Q(1, 10**6)),
            replace(s, bounds=(*s.bounds[:3], s.bounds[3] + 1, s.bounds[4])),
        ):
            with self.assertRaisesRegex(ValueError, "miter"):
                base_guide(body, bad)
        self.assertEqual(snapshot, encode(body))

    def test_shrinking_miter(self):
        # The former fixed longitudinal stations overstretched the last
        # sector on the short side at R0.51. Preserve its relative length.
        _, s = definition(fixture())
        t = replace(s, guide=s.radius, radius=Q(51, 100))

        def corner(stock):
            a, _, ys, zs = next(sections(stock))
            return [b for b in side(stock, 0, a, ys, zs) if b.key[0] == "rim-x"]

        before, after = corner(s), corner(t)
        self.assertEqual([b.key for b in before], [b.key for b in after])
        for cells in (after, moved(after)):
            for b in cells:
                det, k2, _ = certify(b.net)
                self.assertGreater(det, 0)
                self.assertLessEqual(k2, 50**2)
        cylinder(t, after)

        def fractions(stock, blocks):
            x, _, y, Y, h = stock.bounds
            r = stock.radius
            return {
                (v - y - r) / (Y - y - 2 * r)
                for u, v, w in vertices(blocks)
                if u == x + r and w == h
            }

        stations = fractions(s, before)
        self.assertGreater(len(stations), 3)
        self.assertEqual(stations, fractions(t, after))

    def test_refuse(self):
        m = fixture()
        snapshot = encode(m)
        _, s = definition(m)
        for kw in (
            {"radius": 2 * s.depth},
            {"radius": 3 * s.radius},
            {"guide": 2 * s.depth},
        ):
            with self.assertRaisesRegex(ValueError, "overlaps|station"):
                list(sections(replace(replace(s, guide=s.radius), **kw)))
        with self.assertRaisesRegex(ValueError, "off lattice"):
            compile_native(m, guide=Q(5, 3))
        with self.assertRaisesRegex(ValueError, "unexpected layout"):
            compile_native(m, guide=2.1)
        # Increasing the radius too far compresses a fixed neighbouring lane.
        with self.assertRaisesRegex(ValueError, "orientation/quality not proved"):
            compile_native(revise(m, {"radius_mm": 5000000}), guide=s.radius)
        self.assertEqual(snapshot, encode(m))

    @unittest.skipUnless(os.getenv("SCT_CROSS_OCCT"), "full native and STEP replay")
    def test_edit(self):
        from cross_connectivity import compare
        from cross_incidence import incidence, generators

        m, bs, _ = compile_native(fixture())
        snap = encode(m)
        _, s = definition(m)
        left = incidence(m["body"], bs, generators(s))
        edit = dict(radius_mm=2100000)
        x, cs, audit = compile_edit(m, edit)
        _, t = definition(x)
        self.assertEqual(t.guide, s.radius)
        self.assertEqual(t.radius, Q(21, 10))
        self.assertNotEqual(
            len(list(sections(t))),
            len(list(sections(definition(revise(fixture(), edit))[1]))),
        )
        right = incidence(x["body"], cs, generators(t))
        self.assertTrue(any(not c["changes"] for c in compare(left, right)["fine"]))
        self.assertEqual(
            sum(np.array_equal(a.net, b.net) for a, b in zip(bs, cs, strict=True)), 5994
        )
        self.assertEqual(encode(m), snap)
        cold_equivalence(self, bs, cs)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "round.step"
            for body, scale in (
                (x["body"], 1),
                (pack(moved(cs), lambda c: c.key[0])[0], 8),
            ):
                path.write_text(step(body))
                v = float(
                    subprocess.check_output(
                        [os.environ["SCT_CROSS_OCCT"], path], text=True
                    ).split()[0]
                )
                self.assertAlmostEqual(v * scale / audit["volume"], 1, places=10)
        restored, _, _ = compile_edit(json.loads(encode(x)), dict(radius_mm=2000000))
        self.assertEqual(restored["body"], m["body"])
