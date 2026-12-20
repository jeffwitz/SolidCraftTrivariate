"""Re-read every archived Q2 field at the new sites, alongside both cubics."""

from pathlib import Path
import sys
import numpy as np
from axial_read import read, RESULTS
from axial_jumps import jumps
from cubic import Cubic


def verify(root, key):
    prior = RESULTS / "axial-floor-fem"
    for variant in "0b1":
        for load in "PU":
            for q in (4, 6):
                name = f"{key}{variant}{load}{q}-stress.npz"
                a = np.load(prior / name)
                b = np.load(root / name)
                for field in ("xyz", "u", "near", "opening", "rim"):
                    np.testing.assert_allclose(
                        b[field][: len(a[field])], a[field], atol=1.0e-9, rtol=0
                    )


if __name__ == "__main__":
    root, key, op = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    if op == "jumps":
        jumps(root, key, Cubic, ("c", "s"))
    elif op == "fields":
        read(
            root,
            key,
            additional=[(Cubic, k, root) for k in "cs"],
            source=RESULTS / "axial-floor-fem",
        )
        verify(root, key)
    else:
        raise ValueError("unknown readback")
