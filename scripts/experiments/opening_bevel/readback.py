"""Recompute reported stress errors from raw tensors without the solve stack."""

import json
from pathlib import Path
import sys
import numpy as np


def von_mises(stress):
    # Principal-stress differences, independent of the assembly's deviator.
    a, b, c = np.moveaxis(np.linalg.eigvalsh(stress), -1, 0)
    return np.sqrt(((a - b) ** 2 + (a - c) ** 2 + (b - c) ** 2) / 2)


def readback(folder):
    data = json.loads((folder / "metrics.json").read_text())
    with np.load(folder / "stresses.npz") as raw:
        xyz = raw["xyz"]
        if xyz.shape != (2, 2, 2224, 3):
            raise ValueError("incomplete stations")
        ref = von_mises(raw["P5"])
        for name in (
            "P4",
            "fitted",
            "matched-rail-smooth6",
            "matched-rail-smooth8",
            "q6",
            "q8",
        ):
            y = von_mises(raw[name])
            reports = (
                data["reference_profiles"] if name == "P4" else data[name]["profiles"]
            )
            for k, (i, j) in enumerate(np.ndindex(2, 2)):
                x = xyz[i, j]
                u = y[i, j]
                v = ref[i, j]
                a, b = np.argmax(u), np.argmax(v)
                r = reports[k]
                expected = [
                    np.sqrt(np.sum((u - v) ** 2) / np.sum(v * v)),
                    abs(u[a] / v[b] - 1),
                    u[a],
                    v[b],
                    np.linalg.norm(x[a] - x[b]),
                ]
                np.testing.assert_allclose(
                    [r[key] for key in ("vm", "error", "peak", "ref", "motion")],
                    expected,
                    atol=1e-10,
                    rtol=1e-10,
                )
                same = (x[a, 0] < 10) == (x[b, 0] < 10)
                ok = max(expected[:2]) <= 0.05 and (
                    j != 0 or (same and expected[4] <= 0.75)
                )
                if bool(ok) != r["passed"]:
                    raise ValueError("inconsistent gate")
            print(name, "verified", len(reports), "profiles")


if __name__ == "__main__":
    readback(Path(sys.argv[1]))
