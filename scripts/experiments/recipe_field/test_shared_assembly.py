"""Equivalence and invalidation gates for the optional fitted THB cache."""

from contextlib import ExitStack, redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import elastic
from assembly_store import store
from crossing import Block
from maps import affine_control, transforms
from space import Mesh, Space
from test_field import pair


def changed(source, change, reverse=False):
    blocks = []
    for i, net in enumerate(source.nets):
        data, tags = net.copy(order="K"), source.tags[i].copy()
        change(data, tags, i)
        blocks.append(Block((i,), data, tags))
    return Mesh(blocks[::-1] if reverse else blocks)


def measure(q, pieces):
    # The curved top has y(v) = (1.5v-.5v²)/(1+v-v²). Compare its discrete
    # resultant without using the solver's surface evaluation or normals.
    x, w = np.polynomial.legendre.leggauss(q)
    v = (np.arange(pieces)[:, None] + (x + 1) / 2) / pieces
    return (((1.5 - v + v**2) / (1 + v - v**2) ** 2) @ w).sum() / (2 * pieces)


class Sharing(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "private"
        self.enterContext(redirect_stdout(StringIO()))

    def compare(self, s, q, *, direct=False, skip=False, **kwargs):
        ref, load, audit = elastic.assemble(s, q, **kwargs)
        with store(self.path) as cache, ExitStack() as stack:
            forbidden = ["tabulate", "structure"] if skip else []
            if direct:
                forbidden.append("isotropic")
            for key in forbidden:
                stack.enter_context(
                    patch.object(elastic, key, side_effect=AssertionError(key))
                )
            k, f, new = elastic.assemble(s, q, **kwargs, cache=cache)
        stats = new.pop("reuse")
        self.assertEqual(new, audit)
        for left, right in (
            (k.indptr, ref.indptr),
            (k.indices, ref.indices),
            (k.data, ref.data),
            (f, load),
        ):
            np.testing.assert_array_equal(left, right)
        self.assertEqual(stats["stiffness"], direct)
        if not direct:
            self.assertEqual(stats["products"] + stats["integrated"], s.spans)
        return stats, k, f, new

    def test_seeded_discrete_work_and_reuse(self):
        rng = np.random.default_rng(265130)
        for i in range(52):
            curved = bool(i % 2)
            scale = rng.uniform(0.25, 5)
            origin = rng.uniform(-9, 9, 3)
            rot = np.roll(np.eye(3), i % 3, axis=1)

            def transform(h, tags, e):
                h[..., :3] = scale * h[..., :3] @ rot + h[..., 3:] * origin

            mesh = changed(pair(curved), transform, reverse=bool(i % 3))
            levels = [i // 2 % 2, 0]
            s = Space(mesh, levels)
            q = 6 if i % 5 else 4
            first, *_ = self.compare(s, q)
            self.assertEqual(first["integrated"], s.spans)
            t = rng.normal(size=3)
            second, *_ = self.compare(s, q, direct=True, skip=True, traction=t)
            self.assertGreater(second["traces"], 0)
            e = rng.uniform(1000, 250000)
            nu = rng.uniform(-0.35, 0.42)
            mu = e / (2 * (1 + nu))
            lame = (2 * mu * nu / (1 - 2 * nu), mu)
            stats, k, f, audit = self.compare(s, q, skip=True, lame=lame, traction=t)
            self.assertTrue(stats["scatter"])
            self.assertEqual(stats["products"], s.spans)
            area = scale**2 * (
                sum(measure(q, 2**lev) for lev in levels) if curved else 2
            )
            np.testing.assert_allclose(f.sum(0), area * t, rtol=1e-10)
            a = rng.normal(size=(3, 3))
            disp = affine_control(s) @ a.T
            eps = (a + a.T) / 2
            sigma = e / (1 + nu) * (eps + np.eye(3) * nu * np.trace(eps) / (1 - 2 * nu))
            np.testing.assert_allclose(
                np.vdot(disp, elastic.apply(k, disp)),
                audit["volume"] * np.vdot(eps, sigma),
                rtol=2e-10,
            )

    def test_fixed_net_but_moving_affine_stencil(self):
        def move(h, tags, i):
            if i:
                h[-1, ..., 0] += 0.25 * h[-1, ..., 3]

        original = pair(True)
        a = Space(original, [0, 1])
        b = Space(changed(original, move), [0, 1])
        np.testing.assert_array_equal(a.mesh.nets[0], b.mesh.nets[0])
        _, j, t = next(transforms(a, 0))
        _, k, v = next(transforms(b, 0))
        np.testing.assert_array_equal(j, k)
        self.assertFalse(np.array_equal(t, v))
        self.compare(a, 4)
        stats, *_ = self.compare(b, 4)
        self.assertTrue(stats["scatter"])
        self.assertEqual(stats["products"], 0)

        def middle(h, tags, i):
            if i:
                h[1, 1, 1, 0] -= 0.02

        stats, *_ = self.compare(Space(changed(original, middle), [0, 1]), 4)
        self.assertEqual(stats["products"], 1)
        self.assertEqual(stats["integrated"], 8)

    def test_renumbering_refinement_quadrature_and_clamp(self):
        m = pair(True)
        self.compare(Space(m, [0, 1]), 4)
        other = changed(m, lambda *x: None, reverse=True)
        s = Space(other, [1, 0])
        self.assertFalse(self.compare(s, 4)[0]["graph"])
        stats, *_ = self.compare(s, 6)
        self.assertTrue(stats["scatter"])
        self.assertEqual(stats["products"], 0)
        refined = Space(other, [2, 1])
        self.assertFalse(self.compare(refined, 6)[0]["graph"])
        self.compare(refined, 6, skip=True, direct=True)

        def flip(h, tags, i):
            for k, v in tags.items():
                tags[k] = {"top": "base", "base": "top"}.get(v, v)

        flipped = Space(changed(other, flip), [2, 1])
        self.assertEqual(flipped.nfree, refined.nfree)
        self.assertFalse(self.compare(flipped, 6)[0]["graph"])
        # The same K can be used, but the resultant follows the current labels.
        for tag in flipped.mesh.tags:
            for side, value in tag.items():
                if value == "top":
                    tag[side] = "other"
        _, _, f, _ = self.compare(flipped, 6, skip=True, direct=True)
        self.assertFalse(f.any())

    def test_level_three_under_a_new_load(self):
        s = Space(pair(True), [2, 3])
        self.compare(s, 4)
        stats, *_ = self.compare(
            s, 4, skip=True, direct=True, traction=[0.75, -0.25, -0.5]
        )
        self.assertEqual(stats["traces"], 16 + 64)

    def test_layout_mismatch_is_a_conservative_miss(self):
        source = pair(True)
        self.compare(Space(source, [0, 0]), 4)
        before = source.nets[0]
        source.nets[0] = before.copy(
            order="C" if not before.flags.c_contiguous else "F"
        )
        self.assertNotEqual(source.nets[0].strides, before.strides)
        np.testing.assert_array_equal(source.nets[0], before)
        stats, *_ = self.compare(Space(source, [0, 0]), 4)
        self.assertTrue(stats["scatter"])
        self.assertEqual(stats["products"], 1)

    def test_evicted_chunk_and_changed_implementation(self):
        s = Space(pair(False), [0, 0])
        self.compare(s, 4)
        with store(self.path) as cache:
            cache.db.execute("DELETE FROM blocks WHERE length(key)=40")
        self.assertEqual(self.compare(s, 4, skip=True)[0]["products"], 2)
        with patch("assembly_store.implementation", return_value=b"changed"):
            self.assertFalse(self.compare(s, 4)[0]["graph"])

    def test_corruption_and_transactional_rollback(self):
        s = Space(pair(True), [0, 1])
        self.compare(s, 4)
        db = self.path / "integrals.sqlite"
        saved = db.read_bytes()
        with self.assertRaisesRegex(OSError, "cancelled"):
            with store(self.path) as cache:
                elastic.assemble(s, 6, cache=cache)
                raise OSError("cancelled")
        self.assertEqual(db.read_bytes(), saved)
        with store(self.path) as cache:
            cache.db.execute("UPDATE blocks SET data=zeroblob(length(data))")
        with self.assertRaisesRegex(ValueError, "Corrupt"):
            with store(self.path) as cache:
                elastic.assemble(s, 4, cache=cache)

    def test_live_adaptive_reuses_both_stages_and_not_the_scores(self):
        import json
        import os
        import live_thb
        from test_live_thb import job

        m = pair(True)
        # Wall x=2+.15 A(v) B1(w); y=Y(v); z=w+.06 A(v) B1(w).
        # Integrate in z: integral B1(w) dz = 1/3 by symmetry. Independent
        # wall integral, not the volume returned by either matrix assembly.
        m.nets[1][-1, 1, 1, 0] += 0.06 * m.nets[1][-1, 1, 1, 3]
        side = (0, 1)
        m.tags[1][side] = "lateral"
        x, w = np.polynomial.legendre.leggauss(20)
        v = (1 + x) / 2
        a = 3 * v * (1 - v) / (1 + v - v**2)
        y = (1.5 - v + v**2) / (1 + v - v**2) ** 2
        volume = 2 + 0.05 * (w @ (a * y)) / 2
        audit = dict(source="paired", top_area=2, volume=volume, hexes=2, sha256="mock")
        pub = self.enterContext(patch.object(live_thb, "publish"))
        self.enterContext(patch.object(live_thb, "rebuild", return_value=(m, audit)))
        self.enterContext(
            patch("assembly_store.worker_store", side_effect=lambda: store(self.path))
        )
        self.enterContext(patch.dict(os.environ, SCT_THB_REUSE="1"))

        def run(name, multiplier):
            root = self.path.parent / name
            root.mkdir()
            (root / "feature.json").write_text("{}")
            (root / "job.json").write_text(json.dumps(job((0, 0, -multiplier))))
            live_thb.run(root, 3, name, None)
            return root

        old = run("first", 1)
        with patch.object(
            elastic, "tabulate", side_effect=AssertionError("quadrature repeated")
        ):
            new = run("second", 2)
        for tag in ("marking", "solution"):
            info = json.loads((new / (tag + ".json")).read_text())
            self.assertTrue(info["reuse"]["stiffness"])
            with (
                np.load(old / (tag + ".npz")) as ref,
                np.load(new / (tag + ".npz")) as change,
            ):
                self.assertGreater(ref["indicator"].max(), 0)
                np.testing.assert_array_equal(
                    change["levels"], [0, 1] if tag == "marking" else [2, 3]
                )
                np.testing.assert_allclose(
                    change["u"], 2 * ref["u"], rtol=1e-9, atol=1e-14
                )
                np.testing.assert_allclose(
                    change["indicator"], 4 * ref["indicator"], rtol=1e-9
                )
        self.assertEqual(pub.call_count, 2)
        audit.pop("source")
        with self.assertRaisesRegex(ValueError, "shared native"):
            run("unpaired", 1)

    def test_bounds_and_path(self):
        with store(self.path, limit=1 << 20) as cache:
            for i in range(30):
                cache.write(bytes([i]), np.ones(10000))
            self.assertIsNone(cache.read(bytes([0]), np.float64))
            self.assertIsNotNone(cache.read(bytes([29]), np.float64))
        db = self.path / "integrals.sqlite"
        self.assertLessEqual(db.stat().st_size, 1 << 20)
        redirect = self.path.parent / "link"
        redirect.symlink_to(self.path)
        with self.assertRaises(ValueError), store(redirect):
            self.fail("redirected cache")
        self.path.chmod(0o755)
        with self.assertRaises(ValueError), store(self.path):
            self.fail("shared cache")


if __name__ == "__main__":
    unittest.main()
