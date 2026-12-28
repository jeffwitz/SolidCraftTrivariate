"""Reassemble the Q2 controls in isolation to measure stored entries."""

import json, tempfile, shutil
from pathlib import Path
from contextlib import chdir
from loaded import solve
from boss_transfer import sector
import sys
import numpy as np


def repeat(label):
    case = "step" if label == "vary" else label
    name = label + "-20-6-strip"
    cfg = json.loads(Path(name + ".json").read_text())
    with np.load(name + ".npz") as f:
        X, U = f["X"], f["U"]
    with tempfile.TemporaryDirectory() as d:
        for ext in (".body.json", ".step"):
            shutil.copyfile(case + ext, Path(d) / (case + ext))
        with chdir(d):
            if case == "boss":
                sector(20, "strip")
            else:
                solve(label, 20, 6, "strip")
            new = json.loads(Path(name + ".json").read_text())
            with np.load(name + ".npz") as f:
                assert np.array_equal(f["X"], X)
                assert abs(f["U"] - U).max() < 1e-10 * abs(U).max()
    assert new["free"] == cfg["free"] and new["source"] == cfg["source"]
    Path(label + "-p3-reassembly.json").write_text(json.dumps(new, indent=2))


if __name__ == "__main__":
    for c in sys.argv[1:] or ["step", "vary", "pocket", "boss"]:
        repeat(c)
