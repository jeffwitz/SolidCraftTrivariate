import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

_test_argv = sys.argv
sys.argv = [sys.argv[0], ""]
import runop
sys.argv = _test_argv


class CompletedProcess:
    def __init__(self, command, **_kwargs):
        self.command = command
        self.returncode = 0
        self.pid = 1

    def communicate(self, timeout=None):
        output = self.command[self.command.index("--json-out") + 1]
        Path(output).write_text("[]")
        return "", ""


class RunopTimingTests(unittest.TestCase):
    def test_elapsed_time_uses_monotonic_clock(self):
        with tempfile.TemporaryDirectory() as workspace:
            runop.NW = workspace
            with (
                patch("runop.time.monotonic", side_effect=[10.0, 12.5]),
                patch("runop.time.time", side_effect=AssertionError("wall clock used")),
                patch("runop.subprocess.Popen", CompletedProcess),
            ):
                status, elapsed, results, error = runop.run(
                    "input.sc", None, [], "clock-test", install=False
                )

        self.assertEqual(status, 0)
        self.assertEqual(elapsed, 2.5)
        self.assertEqual(results, [])
        self.assertEqual(error, "")


if __name__ == "__main__":
    unittest.main()
