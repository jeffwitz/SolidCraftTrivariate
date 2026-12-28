"""Private diagnostics must not echo source data or file names."""

import io
import json
import random
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch
from subprocess import CompletedProcess
import held_out
import census_local


class Redaction(unittest.TestCase):
    def test_seeded_unknown_data(self):
        rng = random.Random(822)
        with tempfile.TemporaryDirectory() as work:
            for _ in range(50):
                secret = f"secret-{rng.getrandbits(32)}"
                files = [str(Path(work) / f"{secret}-{i}") for i in range(8)]
                for path in files:
                    Path(path).write_text(
                        json.dumps(
                            {
                                "script": {
                                    "commands": [
                                        {
                                            "params": {
                                                "feature": {
                                                    "type": secret,
                                                    "name": secret,
                                                }
                                            }
                                        }
                                    ]
                                }
                            }
                        )
                    )
                self.assertNotIn(secret, str(census_local.census(files)))
                captured = io.StringIO()
                reply = CompletedProcess([], 1, b"", secret.encode())
                with (
                    patch.object(held_out, "call", return_value=reply),
                    redirect_stdout(captured),
                ):
                    self.assertEqual(held_out.main(files), 1)
                self.assertNotIn(secret, captured.getvalue())
                self.assertEqual(
                    held_out.refused(secret.encode()), "unclassified-refusal"
                )

    def test_duplicate_slots(self):
        with self.assertRaises(SystemExit):
            held_out.main(["same"] * 8)


if __name__ == "__main__":
    unittest.main()
