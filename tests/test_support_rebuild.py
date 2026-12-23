"""Cross-version support regression: never rescue a failed or stale build."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "scripts"), *sys.path]):
    from check_support_rebuild import sha256, verify_pass, verify_rebuild


class Replay(unittest.TestCase):
    def setUp(self):
        self.roles = {key: {"model_sha256": sha256(key.encode())} for key in ("a", "b")}
        self.rows = [dict(recipe_sha256=key, build_reused_from_completed_run=False,
                          status="admitted", declared_interface_count=2, exact_trace_count=2,
                          native_inherited_space={name: {"status": "exported"}
                                                  for name in ("pz2_c0", "pz2_inherited_c1")},
                          **value) for key, value in self.roles.items()]
        self.origin = dict(model_execution="built_and_audited", cli_sha256="compiler")
        self.census = dict(run_provenance=self.origin, polygon_recipes=dict(entries=self.rows))
        self.check()

    def check(self):
        verify_pass(self.census, self.roles, "compiler", 4)

    def test_require_the_indicated_constructor_and_fresh_models(self):
        for row, key, wrong in [(self.origin, "cli_sha256", "other"),
                                (self.origin, "model_execution", "cached"),
                                (self.rows[1], "build_reused_from_completed_run", True),
                                (self.rows[0], "status", "refused")]:
            with patch.dict(row, {key: wrong}), self.assertRaises(ValueError):
                self.check()

    def test_reject_replaced_or_missing_members(self):
        self.rows[1] = self.rows[0]
        with self.assertRaises(ValueError):
            self.check()
        self.rows.pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_require_exact_model_and_trace_coverage(self):
        for key in ("model_sha256", "exact_trace_count", "declared_interface_count"):
            with patch.dict(self.rows[1], {key: 0}), self.assertRaises(ValueError):
                self.check()

    def test_require_both_field_exports(self):
        for field in self.rows[0]["native_inherited_space"].values():
            with patch.dict(field, status="refused"), self.assertRaises(ValueError):
                self.check()

    def test_independent_pins_for_roles_and_pairs(self):
        with TemporaryDirectory() as directory:
            live = Path(directory)
            (live / "pairs").mkdir()
            files = [live / "role-index.json", live / "pairs/summary.json"]
            for path in files:
                path.write_bytes(path.name.encode())
            pins = dict(revision="base", role_index_sha256=sha256(files[0].read_bytes()),
                        pair_summary_sha256=sha256(files[1].read_bytes()))
            verify_rebuild(live, pins)
            for path in files:
                path.write_bytes(b"corrupt")
                with self.assertRaises(ValueError):
                    verify_rebuild(live, pins)
                path.write_bytes(path.name.encode())
