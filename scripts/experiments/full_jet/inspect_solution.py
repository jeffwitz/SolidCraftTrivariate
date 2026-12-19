"""Independent principal-stress readback and comparison on the held-out lines."""

import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np
from readback import von_mises


def main(root):
    old = Path(__file__).resolve().parents[3] / "docs/results/opening-bevel-fit"
    data = json.loads((root / "metrics.json").read_text())
    src = np.load(old / "stresses.npz")
    raw = np.load(root / "stresses.npz")
    xyz = src["xyz"]
    target = von_mises(src["P5"])
    for q in ["10", "14"]:
        y = von_mises(raw[q])
        flags = []
        for k, (i, j) in enumerate(np.ndindex(2, 2)):
            x = xyz[i, j]
            u = y[i, j]
            t = target[i, j]
            a = u.argmax()
            b = t.argmax()
            row = data[q]["profiles"][k]
            err = np.linalg.norm(u - t) / np.linalg.norm(t)
            peak = abs(u[a] / t[b] - 1)
            motion = np.linalg.norm(x[a] - x[b])
            np.testing.assert_allclose(
                [row["vm"], row["error"], row["motion"], row["peak"]],
                [err, peak, motion, u[a]],
                rtol=1e-10,
                atol=1e-10,
            )
            flags.append(
                max(err, peak) <= 0.05
                and (j != 0 or ((x[a, 0] < 10) == (x[b, 0] < 10) and motion <= 0.75))
            )
        if flags != [r["passed"] for r in data[q]["profiles"]]:
            raise ValueError("inconsistent gate")
        print(q, "independent line verdicts", flags)
    fig, ax = plt.subplots(
        2, 2, figsize=(12, 6.6), layout="constrained", width_ratios=(1.5, 1)
    )
    for i, sec in enumerate("AB"):
        x = xyz[i, 0]
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
        ref = target[i, 0]
        period = s[-1] + np.linalg.norm(x[0] - x[-1])
        d = (s - s[ref.argmax()] + period / 2) % period - period / 2
        order = d.argsort()
        for j, a in enumerate(ax[i]):
            for values, label, color, style in [
                (ref, "FEM P5", "#1c344f", "-"),
                (von_mises(src["q8"][i, 0]), "Immersed THB q8", "#019778", "--"),
                (y[i, 0], "Fitted C¹ q14", "#d35d24", "-"),
            ]:
                if j:
                    a.plot(
                        d[order], values[order], style, color=color, lw=2, label=label
                    )
                else:
                    a.plot(s, values, style, color=color, lw=1.8, label=label)
            a.set_xlim((-3, 3) if j else (0, s[-1]))
            a.set_ylim(bottom=0)
            a.grid(alpha=0.22)
            a.set_title(
                f"Section {sec}  /  " + ("FEM peak detail" if j else "all stations"),
                loc="left",
            )
            a.set_xlabel("Distance from FEM peak (mm)" if j else "Arc length (mm)")
            a.set_ylabel("von Mises (MPa)")
            if not i and not j:
                a.legend(frameon=False, fontsize=9)
    fig.suptitle(
        "Crossed spline cuts   /   R2 perimeter + 0.25 mm front bevel   /   raw stresses at 0.5 mm",
        fontweight="bold",
    )
    fig.savefig(root / "profiles.png", dpi=150)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
