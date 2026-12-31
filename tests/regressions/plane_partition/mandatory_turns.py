"""An overflow of a boundary point survives frame changes and different arc clocks."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from drawing import ROOT, transform


def check(binary, model):
    with TemporaryDirectory() as work:
        source = Path(work) / "input.json"
        output = Path(work) / "candidate"
        before = json.dumps(model).encode()
        source.write_bytes(before)
        result = subprocess.run(
            [binary, source, output], capture_output=True, text=True, timeout=180
        )
        assert result.returncode == 1, (result.stderr, result.stdout)
        for word in (
            "mandatory turn",
            "feature-3/sketch-2/l3",
            "feature-6/sketch-5/l3",
        ):
            assert word in result.stderr, result.stderr
        assert source.read_bytes() == before and not output.exists()


if __name__ == "__main__":
    path = ROOT / "tests/counterexamples/crossing_tangent_webs.json"
    original = json.loads(path.read_bytes())
    for placement in ((0,), (90, 8, 41, 2), (-90, -15, 23, 3)):
        check(sys.argv[1], transform(original, *placement))
        print("Unrepresentable transverse intersection", placement, flush=True)
