"""Run the public benchmark contract without importing mesh or solver packages."""
import subprocess
import sys
import unittest
from pathlib import Path


class PublicFEMReferenceParts(unittest.TestCase):
    def test_contract(self):
        bench = Path(__file__).resolve().parents[1] / "benchmarks/fem-reference-parts"
        subprocess.run(
            [sys.executable, "-m", "unittest", "-q", "test_replay", "test_archive", "test_cli_study", "test_turned", "test_surface_groups"],
            cwd=bench, check=True, timeout=60,
        )
