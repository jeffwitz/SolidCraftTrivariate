"""Separate, pre-specified diagnostic on the loaded chart and neighbours."""

from pathlib import Path
import sys
import numpy as np
from compare import reference
from reference import run


def report(root, path):
    with np.load(path.with_suffix(".local.3.npz")) as a:
        p = a["P"]
        assert len(p) == 320
        with np.load(path.with_suffix(".3.npz")) as b:
            assert np.allclose(p, b["P"], rtol=0, atol=1e-10)
        e, u = reference(root / "local-counterbored_plate-2.npz", p)
        prev = reference(root / "local-counterbored_plate-2.4.npz", p)
        for label, (work, disp) in [
            ("T2.4", prev),
            ("T2", (e, u)),
            ("C3-local", (a["energy"], a["U"])),
        ]:
            print(
                label,
                f"{work:.10g}",
                f"{100 * abs(work / e - 1):.5f}",
                f"{100 * np.linalg.norm(disp - u) / np.linalg.norm(u):.5f}",
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        for h in (2.4, 2):
            run(root, "counterbored_plate", h, True)
    else:
        report(root, Path(sys.argv[2]))
