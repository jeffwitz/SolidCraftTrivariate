"""Frozen two-sided experiment. Shared solver, locators and interface checks."""

from pathlib import Path
import sys
import numpy as np
from axial_solve import run
from axial_read import read, RESULTS
from axial_jumps import jumps
from cubic import Cubic
from mantle import Transverse

CUBIC = RESULTS / "cubic-axial"


def verify(root, key):
    for variant in "0cs":
        for load in "PU":
            for q in (4, 6):
                file = f"{key}{variant}{load}{q}-stress.npz"
                with np.load(CUBIC / file) as old, np.load(root / file) as new:
                    for field in ("xyz", "u", "near", "opening", "rim"):
                        np.testing.assert_allclose(
                            new[field][: len(old[field])],
                            old[field],
                            atol=1.0e-8,
                            rtol=0,
                        )


if __name__ == "__main__":
    root, key, op = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    if op in ("4", "6"):
        run(key, int(op), root, Transverse, ("d", "e"))
    elif op == "jumps":
        jumps(root, key, Transverse, ("d", "e"))
    elif op == "fields":
        trials = [(Cubic, k, CUBIC) for k in "cs"] + [
            (Transverse, k, root) for k in "de"
        ]
        read(
            root,
            key,
            additional=trials,
            source=RESULTS / "axial-floor-fem",
            quadratics="0",
        )
        verify(root, key)
    else:
        raise ValueError(op)
