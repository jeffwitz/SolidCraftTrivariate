"""Freeze a second whole panel, plus a size guide never used as geometry."""

from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from axial_sites import stations, Floor, read, FIXTURE, bern
from travel import RESULTS


def build(f):
    old = stations(f)
    ref = np.load(RESULTS / "axial-floor-fem/sites.npz")
    for k in old:
        np.testing.assert_array_equal(old[k], ref[k])
    new = stations(
        f,
        (0.119, 0.337, 0.571, 0.903),
        (0.38, 0.79),
        0.71,
        (2.73, 3.37, 5.63, 6.33, 7.58, 7.91),
    )
    data = {k: np.concatenate([old[k], new[k]]) for k in old}
    data["panel"] = np.repeat(["old", "fresh"], len(old["xyz"]))
    if len(data["xyz"]) != 3264 or cKDTree(data["xyz"]).query_pairs(1e-8):
        raise ValueError("missing or duplicate station")
    wire = np.vstack(
        [
            bern(len(c) - 1)(np.linspace(0, 1, 129)) @ c.astype(float)
            for c in f.outer.values()
        ]
    )
    return data, dict(wire=wire, limits=np.array([f.levels[0], f.levels[-1]], float))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for name, panel in zip(
        ("sites", "guide"), build(Floor(read(FIXTURE), archive=True)), strict=True
    ):
        np.savez_compressed(root / (name + ".npz"), **panel)
