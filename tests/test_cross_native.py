"""Wide parent compiler: extraction, immutable revisions and independent transfer."""

import copy
from itertools import product
import json
from pathlib import Path
import os
import random
import subprocess
import tempfile
import unittest
from zipfile import ZipFile

import numpy as np
from src.exact.bernstein import Q, tensor_degree
from src.exact.clamped import spans
from src.nurbs_body.compiled import assemble, extract, boundary_faces, orientation
from src.nurbs_body.patch_step import step
from crossing import Block
from cross_native import compile_native, definition, revise, design, encode
from cross_archive import FIXTURE


def fixture():
    with ZipFile(FIXTURE) as z:
        return json.loads(z.read("feature.json"))


def seeded(rng):
    ns = [rng.randint(2, 4), rng.randint(1, 3), rng.randint(1, 3)]
    dx = [Q(rng.randint(1, 90), rng.randint(1, 70)) for i in ns]
    shift = [Q(rng.randint(-90, 90)) for i in ns]
    # Deliberately exceed a machine word. The map is still affine.
    shift[1] += Q(1, 1 << rng.randint(65, 1500))
    for pos in product(*(range(n) for n in ns)):
        net = np.empty((2, 2, 2, 4), dtype=object)
        for ix in product(range(2), repeat=3):
            net[ix] = [shift[j] + dx[j] * (ix[j] + pos[j]) for j in range(3)] + [Q(1)]
        net = tensor_degree(net, 1, 3 if pos[0] else 2)
        tags = {
            (a, h): "skin"
            for a, h in product(range(3), range(2))
            if pos[a] == h * (ns[a] - 1)
        }
        yield Block(pos, net, tags)


def moved(bs):
    def move(n):
        m = n[..., [2, 0, 1, 3]].copy()
        m[..., :3] = m[..., :3] * Q(1, 2) + m[..., 3:] * np.array([17, 0, -13])
        return m

    return [Block(c.key, move(c.net), c.boundary) for c in bs]


def pack(bs, group=lambda c: None):
    return assemble(
        bs,
        group,
        lambda c: str(c.key),
        lambda *args: dict(feature="skin", lineage={}, metadata={}),
    )


class Parent(unittest.TestCase):
    def test_seeded(self):
        rng = random.Random(243801)
        for _ in range(50):
            bs = list(seeded(rng))
            for b in (bs, moved(bs)):
                body, order = pack(b)
                self.assertEqual(len(body["parents"]), 2)
                self.assertEqual(len(body["interfaces"]), sum(c.key[0] == 0 for c in b))
                out = json.loads(encode(body))
                self.assertEqual(
                    len(list(boundary_faces(out))), sum(len(c.boundary) for c in b)
                )
                for c, p in zip(b, extract(out, order), strict=True):
                    self.assertTrue(np.array_equal(c.net, p))
                view = step(out)
                self.assertEqual(view.count("ADVANCED_FACE("), 10)
                self.assertEqual(view.count("CLOSED_SHELL("), 1)

    def test_do_not_hide_fold_under_one_label(self):
        from src.exact.support import aligned

        a = next(seeded(random.Random(53))).net[0]
        b = a[::-1].copy()
        b[:, :, 1] = 2 * a[-1:, :, 1] - b[:, :, 1]
        self.assertTrue(aligned(a, b))
        b[1, 0, 0] += Q(1, 1 << 201)
        self.assertFalse(aligned(a, b))
        self.assertFalse(aligned(a[:, ::-1], b[:, ::-1]))

    def test_exchange_envelope(self):
        from src.exact.support import exchange
        from src.exact.bernstein import elevate

        rng = random.Random(934)
        for _ in range(50):
            original = np.array(
                [[Q(i), Q(rng.randrange(10)), Q(0), Q(1)] for i in range(9)]
            )
            row = elevate(original, 24)
            row[1, 2] += Q(1, 1 << 64)
            reduced, d = exchange(row, 24, Q(1, 1 << 49))
            self.assertEqual(d, 16)
            self.assertTrue(
                np.array_equal(exchange(row[::-1], 24, Q(1, 1 << 49))[0], reduced[::-1])
            )
            self.assertTrue(np.array_equal(row[[0, -1]], reduced[[0, -1]]))
            row[10, 2] += Q(1, 1000)
            with self.assertRaisesRegex(ValueError, "binary64"):
                exchange(row, 24, Q(1, 1 << 49))
            row[1, 3] = Q(2)
            with self.assertRaisesRegex(ValueError, "rational"):
                exchange(row, 24, Q(1, 1 << 49))

    def test_oriented_trace(self):
        p = next(seeded(random.Random(423))).net[0]
        for x, y, z in product((False, True), repeat=3):
            t = p[:: -1 if y else 1, :: -1 if z else 1]
            self.assertEqual(
                orientation(p, t.swapaxes(0, 1) if x else t),
                dict(swap=x, flip_first=y, flip_second=z),
            )
        t = p.copy()
        t[1, 0, 0] += Q(1, 1 << 1600)
        with self.assertRaises(ValueError):
            orientation(p, t)

    def test_refusals(self):
        bs = list(seeded(random.Random(803)))
        b, o = pack(bs)
        record = encode(b)
        for mutate in [
            lambda x: x["parents"][0]["knots"][0].pop(),
            lambda x: x["parents"][1]["controls"][0].__setitem__(3, 0),
            lambda x: x["parents"].pop(),
        ]:
            y = copy.deepcopy(b)
            mutate(y)
            with self.assertRaises(ValueError):
                extract(y, o)
        self.assertEqual(record, encode(b))
        with self.assertRaises(ValueError):
            pack(bs[:-1])
        with self.assertRaises(ValueError):
            pack(bs + [bs[0]])
        bs[0].net[-1, 1, 0, 0] += Q(1, 1 << 1400)
        with self.assertRaises(ValueError):
            pack(bs)

    def test_atomic_edit(self):
        m = fixture()
        snapshot = encode(m)
        x = revise(m, {"height_mm": 50123000, "depth_mm": 39000000})
        self.assertEqual(definition(x)[1].bounds[-1], Q(50123, 1000))
        self.assertEqual([r[1] for r in design(m)], [r[1] for r in design(x)])
        for changes in (
            {"distance_mm": 234000},
            {"depth_mm": -1},
            {"height": 11},
            {"radius_mm": True},
        ):
            with self.assertRaises(ValueError):
                definition(revise(m, changes))
        for change in (
            lambda x: x["edits"].reverse(),
            lambda x: x["edits"][2].update(wall_feature=x["edits"][1]["wall_feature"]),
            lambda x: x["section"].update(caps=[{}]),
            lambda x: x["section"]["base"].update(height_mm=20),
        ):
            y = copy.deepcopy(m)
            change(y)
            with self.assertRaises(ValueError):
                definition(y)
        self.assertEqual(snapshot, encode(m))

    @unittest.skipUnless(os.getenv("SCT_CROSS_OCCT"), "slow: supply OCCT solid checker")
    def test_complete(self):
        for depth in (40000000, 39000000):
            x, bs, a = compile_native(revise(fixture(), dict(depth_mm=depth)))
            with tempfile.TemporaryDirectory() as work:
                p = Path(work) / "native.step"
                for b, k in ((bs, 1), (moved(bs), 8)):
                    # Forgetting support cuts would close a periodic rim chain.
                    with self.assertRaisesRegex(ValueError, "cyclic knots"):
                        pack(b)
                    body, order = pack(b, lambda c: c.key[0])
                    for c, n in zip(b, extract(body, order), strict=True):
                        self.assertTrue(np.array_equal(c.net, n))
                    p.write_text(step(body if k != 1 else x["body"]))
                    vol = float(
                        subprocess.check_output(
                            [os.environ["SCT_CROSS_OCCT"], p], text=True
                        ).split()[0]
                    )
                    self.assertAlmostEqual(vol * k / a["volume"], 1, places=10)
            self.assertEqual(
                a["hexes"], sum(1 for par in x["body"]["parents"] for _ in spans(par))
            )
            self.assertEqual(
                a["boundary"]["round"],
                sum(
                    r["lineage"]["role"] == "cap_fillet"
                    for r in x["body"]["boundary_regions"]
                ),
            )
            self.assertEqual(
                a["boundary"]["bevel"],
                sum(
                    r["lineage"]["role"] == "cap_chamfer"
                    for r in x["body"]["boundary_regions"]
                ),
            )
            compile_native(json.loads(encode(x)), replay=True)
            self.assertTrue(a["paired_faces"] > a["parent_interfaces"] > 0)
