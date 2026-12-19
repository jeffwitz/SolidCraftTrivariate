"""Independent check of the six tensor archives, no solver dependencies."""

from pathlib import Path
import json
import numpy as np


def mises(s):
    p, q, r = np.moveaxis(np.linalg.eigvalsh(s), -1, 0)
    return np.sqrt(((p - q) ** 2 + (q - r) ** 2 + (r - p) ** 2) / 2)


def check(root):
    ref = np.load(root / "opening-bevel-fit/stresses.npz")
    xyz = ref["xyz"]
    p5 = mises(ref["P5"])
    for tag in [".", "fine", "chord"]:
        d = root / "material-sites" / tag
        meta = json.loads((d / "metrics.json").read_text())
        data = np.load(d / "stresses.npz")
        for q in ("6", "8") if tag == "chord" else ("4", "6"):
            y = mises(data[q])
            s = meta[q]
            if y.shape != p5.shape or not np.isfinite(y).all():
                raise ValueError("incomplete sample")
            flags = []
            for k, (i, j) in enumerate(np.ndindex(2, 2)):
                x = xyz[i, j]
                u = y[i, j]
                t = p5[i, j]
                a = u.argmax()
                b = t.argmax()
                values = [
                    np.linalg.norm(u - t) / np.linalg.norm(t),
                    abs(u[a] / t[b] - 1),
                    np.linalg.norm(x[a] - x[b]),
                ]
                row = s["profiles"][k]
                np.testing.assert_allclose(
                    values,
                    [row[z] for z in ("vm", "error", "motion")],
                    rtol=1e-10,
                    atol=1e-10,
                )
                correct = (x[a, 0] < 10) == (x[b, 0] < 10)
                ok = max(values[:2]) <= 0.05 and (
                    j != 0 or (correct and values[2] <= 0.75)
                )
                flags.append(bool(ok))
                if bool(ok) != row["passed"]:
                    raise ValueError("profile gate mismatch")
            if all(flags) != s["profile_pass"]:
                raise ValueError("profile aggregate mismatch")
            print(tag, q, flags)


if __name__ == "__main__":
    check(Path(__file__).resolve().parents[3] / "docs/results")
