"""Dedicated wide kernel: signed projection, atomic refusal and design handles."""

from hashlib import sha256
import json
from pathlib import Path
from random import Random
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import canonical_crossing as c
from cross_archive import FIXTURE
from cross_native import definition
from fieldcraft_study import design_rows


class Desktop(unittest.TestCase):
    def setUp(self):
        box = tempfile.TemporaryDirectory()
        self.addCleanup(box.cleanup)
        self.root = Path(box.name) / "companion"
        self.root.mkdir()
        self.path = self.root.parent / "key"
        self.key, _ = c.keys(self.path, True)
        with ZipFile(FIXTURE) as z:
            self.source = json.loads(z.read("feature.json"))

    def test_seeded_targets(self):
        rng = Random(692)
        for _ in range(50):
            v = rng.randint(1, 5) * 10000 + 200000
            changes = dict(
                radius_mm=rng.randint(175, 225) * 10000,
                depth_mm=rng.randint(380, 410) * 100000,
                distance_mm=v,
                second_mm=v,
                height_mm=rng.randint(480, 520) * 100000,
            )
            x = c.revise(self.source, changes)
            definition(x)
            rows = c.rows(x)
            self.assertEqual(
                [r["target"] for r in rows], [r["target"] for r in c.rows(self.source)]
            )
            self.assertEqual(
                changes, {k: n for r in rows for k, n in r["ticks"].items()}
            )
            x["context"] = c.CONTEXT
            self.assertEqual(
                changes,
                {r["key"]: round(r["value"] * 1000000) for r in design_rows(None, x)},
            )

    def test_projection(self):
        from cryptography.exceptions import InvalidSignature

        data = b"view\n" * (1 << 18)
        with (
            patch.object(c, "step", return_value=data.decode()),
            patch.object(c, "witnesses", return_value={}),
        ):
            result = c.publish(self.root, self.key, self.source, {}, 1)
        uid, rev = result["uuid"], result["revision"]
        name = "cross-" + rev[7:]
        self.assertEqual(c.published(self.root, self.path, uid, rev), data)
        self.assertEqual(result["parts"], 2)
        with self.assertRaises(ValueError):
            c.published(self.root, self.path, "abc", rev)
        tail = self.root / (name + "-1.step")
        contents = tail.read_bytes()
        tail.write_bytes(contents + b"!")
        with self.assertRaises(ValueError):
            c.published(self.root, self.path, uid, rev)
        tail.write_bytes(contents)
        ticket = self.root / (name + ".json")
        text = json.loads(ticket.read_bytes())
        text["payload"] += " "
        ticket.write_bytes(c.encode(text))
        with self.assertRaises(InvalidSignature):
            c.published(self.root, self.path, uid, rev)

    def test_refusal(self):
        uid = self.source["uuid"]
        data = c.encode(self.source)
        revision = c.sha(data)
        path = c.sidecar(self.root, uid, revision)
        path.write_bytes(data + b" ")
        request = dict(uuid=uid, revision=revision, changes=dict(depth_mm=1))
        marker = self.root / "cross-ready.json"
        marker.write_bytes(b"old")
        for payload in [
            request,
            {**request, "uuid": "../a"},
            {**request, "revision": "sha256:abc"},
            {**request, "extra": True},
        ]:
            (self.root / "cross-request.json").write_bytes(c.encode(payload))
            self.assertTrue(c.consume(self.root, self.path))
            self.assertFalse(c.consume(self.root, self.path))
            self.assertEqual(
                json.loads((self.root / "cross-error.json").read_bytes())["request"],
                payload,
            )
            self.assertEqual(marker.read_bytes(), b"old")
            self.assertEqual(
                sha256(path.read_bytes()).digest(), sha256(data + b" ").digest()
            )
        with self.assertRaises(ValueError):
            c.prepare(self.root, self.root / "key", request)

    def test_registration_requires_replay_and_original_identity(self):
        self.source["context"] = c.CONTEXT
        uid = self.source["uuid"]
        data = c.encode(self.source)
        revision = c.sha(data)
        path = c.sidecar(self.root, uid, revision)
        marker = self.root / "cross-ready.json"
        marker.write_bytes(b"pending edit")
        path.write_bytes(data + b" ")
        with self.assertRaises(ValueError):
            c.register(path, self.path)
        path.write_bytes(data)
        with patch.object(c, "compile_native", side_effect=ValueError("invalid")) as fn:
            with self.assertRaisesRegex(ValueError, "invalid"):
                c.register(path, self.path)
            fn.assert_called_once_with(self.source, replay=True)
        self.assertEqual(list(self.root.glob("cross-*.step")), [])
        with (
            patch.object(c, "compile_native", return_value=(None, [], {"volume": 1})),
            patch.object(c, "step", return_value="reproduced"),
            patch.object(c, "witnesses", return_value={}),
        ):
            c.register(path, self.path)
        self.assertEqual(c.published(self.root, self.path, uid, revision), b"reproduced")
        self.assertEqual(marker.read_bytes(), b"pending edit")
        self.assertEqual(path.read_bytes(), data)
