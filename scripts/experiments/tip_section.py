"""Plot a section of each local candidate in the oriented sweep frame."""

from tip_partition import walls, partition, curve, t, r, control_net
import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import sys, json


def draw(a, b, pieces, out):
    fig, axes = plt.subplots(1, 2, figsize=(8, 6), layout="constrained")
    u = np.linspace(0, 1, 151)
    x0 = float(a[0][0])
    x, y = map(float, a[-1])
    h = float((b[0][1] - a[0][1]) / 2)
    lo, hi = float(a[0][1]) - h, float(b[0][1]) + h

    def line(ax, expr, variable, color, lw):
        f = sp.lambdify(variable, list(expr), "numpy")
        ax.plot(*[v + 0 * u for v in f(u)], color=color, lw=lw)

    for ax, title in zip(axes, ["Current sweep", "Local replacement"]):
        ax.set_title(title, color="#163d39", weight="bold")
        ax.set_aspect("equal")
        ax.set_facecolor("#def3ea")
        ax.set_xlim(x0, x + h)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("mm")
        for c in (a, b):
            expr = curve(c)
            xx, yy = sp.lambdify(t, list(expr), "numpy")(u)
            ax.fill_between(xx, yy, y, color="white")
            line(ax, expr, t, "#143c37", 2)
        ax.scatter(x, y, c="#cc5d26", s=35, zorder=6)
    axes[0].plot([x, x], [lo, hi], color="#00836b")
    axes[0].plot([x, x + h], [y, y], color="#00836b")
    for xy, _, _ in pieces:
        for j in (0, 1):
            line(axes[1], xy.subs(t, j), r, "#00836b", 1.5)
    fig.savefig(out, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    body = json.loads(Path(sys.argv[1]).read_bytes())["body"]
    folder = Path(sys.argv[2])
    folder.mkdir(exist_ok=True, parents=True)
    for i, (names, a, b, lo, hi, frame) in enumerate(walls(body)):
        try:
            pieces, vol = partition(a, b, lo, hi)
        except ValueError as exc:
            print(names, exc)
            continue
        nets = [control_net(xy, lo, hi).tolist() for xy, _, _ in pieces]
        data = dict(
            source=names,
            frame=frame,
            volume=str(vol),
            local_controls=nets,
            normalized_bounds=[str(q) for _, q, _ in pieces],
        )
        (folder / f"tip-{i}.json").write_text(json.dumps(data, default=str, indent=2))
        draw(a, b, pieces, folder / f"tip-{i}.png")
        print(names, frame, vol.evalf(), [float(q) for _, q, _ in pieces])
