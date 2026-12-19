"""Independent gate replay from principal values of archived tensors."""

import json
import sys
from pathlib import Path

import numpy as np
from readback_trial import mises


def main(root):
    truth = root.parent / "opening-bevel-fit"
    reference = json.loads((truth / "metrics.json").read_text())["fem"][-1]
    f = np.load(truth / "stresses.npz")
    x = f["xyz"]
    target = mises(f["P5"])
    for name in ("fit", "control", "hybrid"):
        folder = root / name
        raw = np.load(folder / "stresses.npz")
        records = json.loads((folder / "metrics.json").read_text())
        prev = None
        energy = None
        for q in ("6", "8") if name == "fit" else ("4", "6"):
            y = mises(raw[q])
            v = records[q]
            if y.shape != target.shape or not np.isfinite(y).all():
                raise ValueError("bad tensor archive")
            flags = []
            for k, (i, j) in enumerate(np.ndindex(2, 2)):
                t = target[i, j]
                u = y[i, j]
                p = x[i, j]
                a, b = u.argmax(), t.argmax()
                r = v["profiles"][k]
                err = np.linalg.norm(u - t) / np.linalg.norm(t)
                peak = abs(u[a] / t[b] - 1)
                motion = np.linalg.norm(p[a] - p[b])
                np.testing.assert_allclose(
                    [err, peak, motion],
                    [r["vm"], r["error"], r["motion"]],
                    atol=1.0e-10,
                    rtol=1.0e-10,
                )
                same = (p[a, 0] < 10) == (p[b, 0] < 10)
                flags.append(
                    bool(
                        max(err, peak) <= 0.05 and (j != 0 or (motion <= 0.75 and same))
                    )
                )
            tr = v["traces"]
            good = (
                tr["count"] == 2190
                and max(tr["max_xyz_mm"], tr["max_u_mm"]) <= 1e-7
                and max(tr["tensor"], tr["traction"]) <= 1e-5
            )
            balance = max(v["residual"], v["imbalance"]) < 1e-8
            good_base = balance and all(
                abs(v[key] / reference[key] - 1) <= limit
                for key, limit in [("area", 0.001), ("volume", 0.001), ("energy", 0.01)]
            )
            if (good_base, flags, good, all(flags)) != (
                v["base_pass"],
                [r["passed"] for r in v["profiles"]],
                v["jump_pass"],
                v["profile_pass"],
            ):
                raise ValueError("gate mismatch")
            print(name, q, good_base, flags, good)
            if prev is not None:
                changes = np.linalg.norm(prev - y, axis=2) / np.linalg.norm(y, axis=2)
                agree = (
                    max(changes.ravel()) < 0.02
                    and abs(energy / v["energy"] - 1) < 0.002
                )
                if agree != records["order"]["passed"]:
                    raise ValueError("order gate mismatch")
            prev = y
            energy = v["energy"]


if __name__ == "__main__":
    main(Path(sys.argv[1]))
