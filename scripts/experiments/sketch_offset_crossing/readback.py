"""Independent principal-value scores and two competing ends (post-score)."""

import json
from pathlib import Path
import numpy as np


def vm(sigma):
    p = np.linalg.eigvalsh(sigma)
    return np.linalg.norm(p - np.roll(p, 1, axis=-1), axis=-1) / np.sqrt(2)


def data():
    ref = Path(__file__).resolve().parents[3] / "docs/results/opening-bevel-fit"
    old = np.load(ref / "stresses.npz")
    new = np.load("stresses.npz")
    curves = {k: vm(old[k]) for k in ["P4", "P5", "q8"]}
    curves.update({k: vm(new[k]) for k in new.files})
    return old["xyz"], curves


def main():
    x, v = data()
    scores = json.loads(Path("metrics.json").read_text())
    count = 0
    for k in ["bulk6", "bulk9", "offset6", "offset9"]:
        print(k, scores[k]["energy"], scores[k]["base_pass"], scores[k]["faces_pass"])
        for (i, j), r in zip(np.ndindex(2, 2), scores[k]["profiles"]):
            a = v[k][i, j]
            t = v["P5"][i, j]
            p = x[i, j]
            err = np.sqrt(np.sum((a - t) ** 2) / np.sum(t**2))
            peak = abs(a.max() / t.max() - 1)
            motion = np.linalg.norm(p[a.argmax()] - p[t.argmax()])
            side = p[:, 0] < 10
            passed = (
                err <= 0.05
                and peak <= 0.05
                and (j or (side[a.argmax()] == side[t.argmax()] and motion <= 0.75))
            )
            np.testing.assert_allclose(
                [err, peak, a.max(), t.max(), motion],
                [r[name] for name in ["vm", "error", "peak", "ref", "motion"]],
                atol=1e-12,
                rtol=0,
            )
            assert bool(passed) == r["passed"]
            count += 1
            print(
                f"{100 * err:.4f} {100 * peak:.4f} {a.max():.6f} {t.max():.6f} {motion:.5f} {bool(passed)}"
            )
    print("checked", count)
    for i in range(2):
        left = x[i, 0, :, 0] < 10
        for k, a in v.items():
            u = a[i, 0]
            print(
                i,
                k,
                *(
                    round(float(z), 6)
                    for z in [u[left].max(), u[~left].max(), u[v["P5"][i, 0].argmax()]]
                ),
            )
    print(scores["bulk"], scores["offset"])


if __name__ == "__main__":
    main()
