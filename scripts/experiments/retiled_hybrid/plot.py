"""Frozen 0.5 mm lines: peak detail and net change in von Mises."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from readback_trial import mises


def main(folder):
    z = np.load(
        Path(__file__).resolve().parents[3]
        / "docs/results/opening-bevel-fit/stresses.npz"
    )
    control = np.load(folder / "control/stresses.npz")["6"]
    hybrid = np.load(folder / "hybrid/stresses.npz")["6"]
    fig, axes = plt.subplots(
        2, 2, figsize=(12, 6.6), width_ratios=(1.35, 1), layout="constrained"
    )
    for i, sec in enumerate("AB"):
        x = z["xyz"][i, 0]
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
        ref, plain, rich = [mises(f[i, 0]) for f in (z["P5"], control, hybrid)]
        period = s[-1] + np.linalg.norm(x[0] - x[-1])
        d = (s - s[ref.argmax()] + period / 2) % period - period / 2
        r = np.argsort(d)
        a, b = axes[i]
        d = d[r]
        a.plot(d, ref[r], color="#153151", lw=2, label="FEM P5")
        a.plot(d, rich[r], color="#007868", lw=2.7, label="MLS + local rational modes")
        a.plot(d, plain[r], color="#ef9044", ls="--", lw=1.5, label="MLS only")
        a.set_title(f"Section {sec}  /  Raw stress near the FEM peak", loc="left")
        a.set(xlim=(-3, 3), ylabel="von Mises (MPa)")
        b.axhline(0, color="#9aa9bc", lw=1)
        b.plot(d, 1000 * (rich - plain)[r], color="#764b94", lw=1.6)
        b.set_title("Hybrid minus MLS only", loc="left")
        b.set(xlim=(-3, 3), ylabel="Change in von Mises (kPa)")
        for ax in (a, b):
            ax.grid(alpha=0.22)
            ax.axvline(0, color="#9aa9bc", lw=1, ls=":")
            ax.set_xlabel("Signed arc distance to FEM maximum (mm)")
        if i == 0:
            a.legend(fontsize=8, frameon=False)
    fig.suptitle(
        "Retiled crossing   /   R2 fillet and 0.25 mm bevel   /   0.5 mm probes, order 6",
        fontweight="bold",
    )
    fig.savefig(folder / "profiles.png", dpi=155)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
