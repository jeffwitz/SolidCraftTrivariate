"""Independent distance diagnostic and illustration; not the Rust certificate."""

import csv
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import BPoly, PPoly


def readback(stream):
    rows = csv.reader(stream)
    assert next(rows) == ["distance_mm", "arc", "control", "xw", "zw", "w"]
    for distance, group in groupby(rows, lambda row: F(row[0])):
        pts = []
        for i, (_, chain) in enumerate(groupby(group, lambda row: int(row[1]))):
            c = []
            for j, row in enumerate(chain):
                assert [i, j] == list(map(int, row[1:3]))
                c.append([float(F(x)) for x in row[3:]])
            assert min(z[2] for z in c) > 0
            h = BPoly(np.array(c)[:, None, :], [0, 1])(np.linspace(0, 1, 7))
            pts.append(h[:, :2] / h[:, 2:])
        q = np.array(pts)
        np.testing.assert_allclose(
            q[:, -1], np.roll(q[:, 0], -1, axis=0), atol=1e-11, rtol=0
        )
        yield float(distance), q


def inspect(src):
    raw = np.loadtxt(src).reshape(-1, 4, 3)
    assert np.all(raw[:, :, 2] == raw[:, 0:1, 2])
    c = raw[:, :, :2] / raw[:, :, 2:]
    curve = BPoly(c.transpose(1, 0, 2)[:, None, :, :], [0, 1])
    power = PPoly.from_bernstein_basis(curve).c[:, 0].transpose(1, 2, 0)
    lo, hi = c.min(1), c.max(1)

    def gap(p, d):
        # All critical points of squared distance on every eligible cubic.
        ids = np.flatnonzero(
            np.linalg.norm(np.maximum(0, np.maximum(lo - p, p - hi)), axis=1)
            <= d + 0.002
        )
        best = np.inf
        for i in ids:
            x, y = power[i].copy()
            x[-1] -= p[0]
            y[-1] -= p[1]
            roots = np.roots(
                np.convolve(x, np.polyder(x)) + np.convolve(y, np.polyder(y))
            )
            t = np.r_[
                0,
                1,
                roots.real[
                    (abs(roots.imag) < 1e-8) & (roots.real > 0) & (roots.real < 1)
                ],
            ]
            best = min(best, np.min(np.hypot(np.polyval(x, t), np.polyval(y, t))))
        return best - d

    return curve(np.linspace(0, 1, 70)).transpose(1, 0, 2).reshape(-1, 2), gap


def main(path):
    outline, gap = inspect(Path(__file__).with_name("concentric_section.txt"))
    fig = plt.figure(figsize=(12, 7), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.05, 1])
    axes = [fig.add_subplot(g) for g in [grid[0, :], grid[1, 0], grid[1, 1]]]
    with path.open() as f:
        fronts = list(readback(f))
    assert [d for d, _ in fronts] == [0.2, 0.6, 1.0, 1.4, 1.8]
    for d, q in fronts:
        # Include the middle of a line and a join in each selected pair.
        delta = [gap(p, d) for p in q.reshape(-1, 2, 7, 2)[::5, :, 3].reshape(-1, 2)]
        print(
            f"{d:.1f} mm, {len(q)} pieces, {len(delta)} diagnostic distances, max abs error {max(map(abs, delta)):.8g} mm"
        )
        assert max(map(abs, delta)) <= 0.00100001
    for ax, limits in zip(
        axes, [(-12, 34.4, 22, 38.6), (-12, -5.7, 29, 35.9), (27.8, 34.4, 27.3, 34.2)]
    ):
        ax.set_aspect("equal")
        ax.axis(limits)
        ax.set_facecolor("#f0f6f7")
        ax.fill(*outline.T, color="white")
        ax.plot(*outline.T, color="#192e4e", lw=1.8, label="Paroi")
        for (d, q), color in zip(
            fronts, ["#cc4718", "#ee941d", "#059e85", "#116e91", "#6845a0"]
        ):
            ax.plot(
                *q.reshape(-1, 2).T,
                color=color,
                lw=1.4,
                label=f"{d:.1f} mm".replace(".", ","),
            )
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylabel("Z (mm)")
        ax.set_xlabel("X (mm)")
    axes[0].legend(loc="center", ncol=3, frameon=False)
    axes[0].set_title(
        "Ouverture spline · coupe Y = −20 mm · cinq fronts concentriques",
        fontsize=15,
        weight="bold",
        color="#192e4e",
    )
    axes[1].set_title("Retour gauche")
    axes[2].set_title("Retour droit")
    fig.savefig(path.with_suffix(".png"), dpi=165)
    fig.savefig(path.with_suffix(".pdf"))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
