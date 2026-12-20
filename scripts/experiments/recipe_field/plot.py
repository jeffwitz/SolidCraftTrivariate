"""Draw original stations; join samples for display only, never shift the peaks."""

import json
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from readout import controls, vm
from compare import invariant

NAVY = "#102f47"


def lines(root):
    ref = controls()
    xyz = ref["xyz"]
    y = vm(ref["P5"])
    s = np.linalg.norm(np.diff(xyz, axis=2), axis=-1).cumsum(axis=2)
    t = np.concatenate((np.zeros((2, 2, 1)), s), axis=2)
    frozen = np.load(root / "stresses.npz")
    report = json.loads((root / "metrics.json").read_text())
    for key, u in frozen.items():
        x = invariant(u)
        err = np.linalg.norm(x - y, axis=2) / np.linalg.norm(y, axis=2)
        np.testing.assert_allclose(err, report["fitted"][key]["vm"], atol=1.0e-14)
    curves = [
        ("FEM P5", y, NAVY, "-"),
        ("Fitted L0", vm(frozen["L0q6"]), "#cc7633", ":"),
        ("Wall L1", vm(frozen["L1q4"]), "#9159ac", "-."),
        ("Jump L2", vm(frozen["L2q6"]), "#078476", "-"),
        ("Immersed THB", vm(ref["q8"]), "#2662b7", "--"),
    ]
    return t, np.linalg.norm(xyz[:, :, 0] - xyz[:, :, -1], axis=2), curves


def plot(root, extra=None):
    t, closing, curves = lines(root)
    if extra is not None:
        curves = [curves[i] for i in [0, 3, 4]] + [extra]
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#c3d2db",
            "xtick.color": NAVY,
            "ytick.color": NAVY,
            "text.color": NAVY,
            "axes.labelcolor": NAVY,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(12, 6.6))
    fig.subplots_adjust(
        left=0.077, right=0.983, bottom=0.15, top=0.75, wspace=0.16, hspace=0.38
    )
    fig.text(
        0.04,
        0.925,
        "Crossed spline cuts   /   Fitted THB under 1 MPa",
        weight="bold",
        size=19,
    )
    fig.text(
        0.04,
        0.87,
        "Von Mises stress  •  0.5 mm inside the wall  •  2,224 unshifted stations per line  •  P5 is a numerical reference",
        size=11,
    )
    for i, letter in enumerate("AB"):
        s = t[i, 0]
        ref = curves[0][1][i, 0]
        peak = ref.argmax()
        for r in (0, 1):
            a = ax[r, i]
            a.grid(axis="y", color="#dfe6ea", lw=0.8)
            a.set_axisbelow(True)
            if r == 0:
                a.set_title(
                    letter + "    Full profile", loc="left", weight="bold", color=NAVY
                )
                a.set(xlim=(0, s[-1]), xlabel="Distance along contour (mm)")
            else:
                period = s[-1] + closing[i, 0]
                s = (s - s[peak] + 0.5 * period) % period - 0.5 * period
                a.set(xlim=(-1.5, 1.5), xlabel="Distance from FEM peak (mm)")
                a.axvline(0, color="#b3bdc6", lw=1)
            for k, (label, w, col, style) in enumerate(curves):
                v = w[i, 0]
                width = 2.3 if k == 0 else 1.65
                ix = s.argsort() if r else np.arange(len(s))
                if r:
                    ix = ix[abs(s[ix]) < 1.6]
                a.plot(s[ix], v[ix], color=col, ls=style, lw=width, label=label)
                if r:
                    a.scatter(s[v.argmax()], v.max(), s=22, zorder=6, color=col)
            if i == 0:
                a.set_ylabel("Stress (MPa)")
    fig.legend(
        *ax[0, 0].get_legend_handles_labels(),
        loc="center left",
        ncol=len(curves),
        bbox_to_anchor=(0.034, 0.825),
        frameon=False,
        handlelength=3,
    )
    fig.text(
        0.04,
        0.025,
        "Markers: discrete maxima. No stress averaging. Fitted L0 and L2: Gauss 6. Wall L1: Gauss 4. Immersed: native q8.",
        size=9,
        color="#44647a",
    )
    return fig


if __name__ == "__main__":
    path = Path(sys.argv[1])
    plot(path).savefig(path / "profiles.png", dpi=155)
