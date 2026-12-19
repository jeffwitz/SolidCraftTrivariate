"""Independent principal-stress readback of every line; primary-order comparison."""

import json
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from readback import von_mises


NAMES = ("base", "seed", "one", "two")


def verify(data, F, old):
    xyz = old["xyz"]
    target = von_mises(old["P5"])
    for tag in NAMES:
        for q in ("6", "8"):
            y = von_mises(F[tag + q])
            result = data[tag + q]
            flags = []
            for k, (i, j) in enumerate(np.ndindex(2, 2)):
                x = xyz[i, j]
                u = y[i, j]
                t = target[i, j]
                a = u.argmax()
                b = t.argmax()
                r = result["profiles"][k]
                err = np.linalg.norm(u - t) / np.linalg.norm(t)
                peak = abs(u[a] / t[b] - 1)
                motion = np.linalg.norm(x[a] - x[b])
                np.testing.assert_allclose(
                    [r["vm"], r["error"], r["motion"], r["peak"]],
                    [err, peak, motion, u[a]],
                    rtol=1e-10,
                    atol=1e-10,
                )
                flags.append(
                    bool(
                        max(err, peak) <= 0.05
                        and (
                            j != 0
                            or ((x[a, 0] < 10) == (x[b, 0] < 10) and motion <= 0.75)
                        )
                    )
                )
            if (
                flags != [r["passed"] for r in result["profiles"]]
                or all(flags) != result["profile_pass"]
            ):
                raise ValueError("inconsistent gate")
            if tag != "base" and not result["identity_pass"]:
                raise ValueError("non-Galerkin change")
            print(
                tag,
                q,
                "line checks",
                flags,
                "base",
                result["base_pass"],
                "contacts",
                result["jump_pass"],
            )
        y0 = von_mises(F[tag + "6"])
        changes = np.linalg.norm(y - y0, axis=2) / np.linalg.norm(y, axis=2)
        np.testing.assert_allclose(
            changes.ravel(), data[tag + "_order"]["profiles"], atol=1e-12
        )


def plot(folder):
    olddir = Path(__file__).resolve().parents[3] / "docs/results/opening-bevel-fit"
    data = json.loads((folder / "metrics.json").read_text())
    raw = np.load(folder / "stresses.npz")
    old = np.load(olddir / "stresses.npz")
    verify(data, raw, old)
    fig, ax = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    ordered = [data[t + "8"] for t in NAMES]
    ref = json.loads((olddir / "metrics.json").read_text())["q8"]
    x = np.array([r["dofs"] for r in ordered]) / 1000
    for a, title, fn in [
        (ax[0, 0], "Half-work error", lambda r: r["energy_error"]),
        (
            ax[0, 1],
            "Larger of the two 0.5 mm profile errors",
            lambda r: max(r["profiles"][i]["vm"] for i in [0, 2]),
        ),
    ]:
        a.plot(
            x,
            [100 * fn(r) for r in ordered],
            "o-",
            color="#b44b25",
            label="Fitted ladder",
        )
        a.scatter(
            ref["dofs"] / 1000,
            100 * fn(ref),
            color="#008377",
            s=55,
            marker="D",
            label="Immersed THB",
        )
        a.set(
            xlabel="Free displacement components (thousands)",
            ylabel="Relative error vs FEM (%)",
            ylim=(0, None),
        )
        a.set_title(title, loc="left")
        a.legend(frameon=False, fontsize=9)
    for i, sec in enumerate("AB"):
        a = ax[1, i]
        p = old["xyz"][i, 0]
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        for signal, label, color, style in [
            (old["P5"], "FEM P5", "#142c4f", "-"),
            (old["q8"], "Immersed THB", "#008377", "--"),
            (raw["base8"], "Fitted base", "#8c8a9e", ":"),
            (raw["two8"], "Fitted + wall THB L2", "#b44b25", "-"),
        ]:
            a.plot(
                s, von_mises(signal[i, 0]), ls=style, color=color, lw=1.8, label=label
            )
        a.set(
            xlabel="Distance along probe line (mm)",
            ylabel="von Mises (MPa)",
            xlim=(0, s[-1]),
            ylim=(0, None),
        )
        a.set_title(f"Section {sec}  /  raw stresses, 0.5 mm", loc="left")
        a.legend(fontsize=8, frameon=False)
    for a in ax.ravel():
        a.grid(alpha=0.22)
    fig.suptitle(
        "Crossed spline cuts   /   R2 perimeter + 0.25 mm front bevel   /   native wall refinement",
        fontweight="bold",
    )
    fig.savefig(folder / "comparison.png", dpi=155)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
