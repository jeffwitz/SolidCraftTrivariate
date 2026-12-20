"""Detached design addresses, replay and conservative external-view sizing."""

from copy import deepcopy
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import fieldcraft_study as study  # noqa: E402
from native_result_view import fieldcraft_resolution  # noqa: E402


class Display(unittest.TestCase):
    def test_limit_no_skipped_charts(self):
        self.assertEqual(fieldcraft_resolution(100, 6), 6)
        self.assertEqual(fieldcraft_resolution(990, 6), 3)
        self.assertEqual(fieldcraft_resolution(990, 2), 2)
        self.assertEqual(fieldcraft_resolution(10_000, 6), 1)
        with self.assertRaises(ValueError):
            fieldcraft_resolution(10_001, 6)


@unittest.skipUnless(
    (study.BIN / "examples/fieldcraft_variant").is_file(), "build fieldcraft_variant"
)
class Tree(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        with (
            patch.object(study, "STORE", Path(tmp.name)),
            patch.dict(os.environ, SCT_STUDY_LANGUAGE="en"),
        ):
            self.folder = study.new_study(
                ROOT / "tests/regressions/pocket_source_domain/compact.json", tree=True
            )
        self.cfg = study.read_json(self.folder / "settings.json")
        self.source = self.folder / "source.json"

    def tearDown(self):
        self.assertEqual(study.sha256(self.source), self.cfg["digest"])
        self.assertEqual(study.read_json(self.folder / "settings.json"), self.cfg)

    def test_edit_snapshot_not_document(self):
        cfg = deepcopy(self.cfg)
        self.assertEqual(
            [x["label"] for x in cfg["dimensions"]],
            ["1 · Height", "2 · Depth", "2 · Radius"],
        )
        for row, v in zip(cfg["dimensions"], [8.5, 1.8, 1.75], strict=True):
            row["value"] = v
        with patch.dict(os.environ, SCT_STUDY_LANGUAGE="en"):
            preview = Path(study.execute(self.folder, cfg, "preview")["path"])
            self.assertTrue(preview.is_file())
            feature = preview.parent / "feature.json"
            self.assertEqual(study.design_rows(feature), cfg["dimensions"])
            self.assertNotEqual(study.sha256(feature), self.cfg["digest"])
        restored = Path(study.execute(self.folder, self.cfg, "preview")["path"])
        self.assertEqual(
            study.sha256(restored.parent / "feature.json"), self.cfg["digest"]
        )

    def test_refuse_stale_reordered_and_off_grid(self):
        wrong = deepcopy(self.cfg["dimensions"])
        for v in [False, -1, 0, 1.0000001, float("nan"), 1000]:
            wrong[1]["value"] = v
            with self.assertRaises(ValueError):
                study.execute(self.folder, dict(self.cfg, dimensions=wrong), "preview")
        rows = self.cfg["dimensions"]
        for edit in [
            dict(tree=False),
            dict(digest="stale"),
            dict(design_digest="fake"),
            dict(dimensions=rows[::-1]),
            dict(dimensions=rows[:-1]),
        ]:
            with self.assertRaises(ValueError):
                study.execute(self.folder, self.cfg | edit, "preview")
        self.assertFalse(list(self.folder.glob("preview-*/feature.json")))
