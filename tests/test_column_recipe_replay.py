"""Positive contracts for the opt-in recipe replay in published geometry."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from tests.references import replay_geometry_recipes as replay


class ColumnReplay(unittest.TestCase):
    def test_inventory_remains_positive_and_complete(self):
        cases, excluded = replay.inventory()
        contracts = replay.column_contracts(cases)
        self.assertEqual(len(contracts), 15)
        self.assertEqual(sum(mode == "bounded" for mode, _ in contracts.values()), 4)
        self.assertTrue(set(contracts).isdisjoint(x["source"] for x in excluded))
        self.assertTrue(set(contracts) <= {s for s, _, ok in cases if ok})

    def test_bad_contracts_fail_closed(self):
        cases = [("tests/regressions/a", {"family": "sketch_layers_v2"}, True)]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "manifest.csv"
            for rows in ("b,exact,r", "a,unknown,r", "a,exact,", "a,exact,r\na,exact,r"):
                path.write_text("source,mode,legacy_refusal\n" + rows + "\n")
                with self.assertRaises(ValueError):
                    replay.column_contracts(cases, path)

    def test_atomic_refusal_and_native_restore_are_both_required(self):
        legacy = subprocess.CompletedProcess([], 1, json.dumps({"status": "error", "reason": "r"}))
        with tempfile.TemporaryDirectory() as work, patch.object(replay.subprocess, "run") as run:
            def check(mode="exact", preserved=True):
                return replay.column_replay(Path("cli"), Path("input"), work,
                                            (mode, "r"), legacy, preserved)

            with self.assertRaises(ValueError):
                check(preserved=False)
            run.assert_not_called()
            run.return_value = subprocess.CompletedProcess([], 0, "", "")
            with self.assertRaisesRegex(ValueError, "certificates"):
                check("bounded")

            step = b"FILE_NAME('SolidCraft boundary','2026-01-01T00:00:00Z');\nDATA;\n"

            def build(args, **kwargs):
                if args[1] == "export-host-step":
                    Path(args[-1]).write_bytes(step + b"changed")
                else:
                    Path(args[2]).with_suffix(".step").write_bytes(step)
                return subprocess.CompletedProcess(args, 0, "", "")

            run.side_effect = build
            with self.assertRaisesRegex(ValueError, "STEP changed"):
                check()
