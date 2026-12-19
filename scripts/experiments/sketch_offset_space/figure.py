"""Draw from the new geometry alone. The encastre is an artificial cut."""

import matplotlib.pyplot as plt
import numpy as np
from replay_sector import PROBE
from history import parse, fixture
from space import Space, grid
from audit_sector import witness


def draw(s):
    d = s.turn.d
    dark, teal, red, gold = "#172f49", "#00877b", "#cb3045", "#ce751f"
    fig = plt.figure(figsize=(14, 9), layout="constrained")
    panels = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.3])
    ax = fig.add_subplot(panels[0, :2])
    zoom = fig.add_subplot(panels[1, 0])
    plan = fig.add_subplot(panels[1, 1])
    view = fig.add_subplot(panels[:, 2], projection="3d")
    u = np.linspace(0, 1, 401)
    r = np.linspace(0, 1, 51)
    t = witness(s, PROBE)["parameters"][2]
    for a in [ax, zoom]:
        for c in d.side:
            a.plot(*c(u).T, color=dark, lw=2)
        for line in grid(s, [np.unique(s.u.t), r, [t]])[:, :, 0]:
            a.plot(*line[:, [0, 2]].T, color="#93a7b6", lw=0.8)
        for k, line in enumerate(
            grid(s, [u, np.unique(s.r.t), [t]])[:, :, 0].transpose(1, 0, 2)
        ):
            a.plot(
                *line[:, [0, 2]].T,
                color=dark
                if not k
                else gold
                if k == len(np.unique(s.r.t)) - 1
                else teal,
                lw=1.2,
            )
        a.scatter(*PROBE[::2], color=red, s=55, edgecolor="white", zorder=10)
        a.set_xlabel("X (mm)")
        a.set_ylabel("Z (mm)")
        a.set_aspect("equal")
    ax.set_ylim(15, 41)
    ax.set_title("Lateral sketch and rebuilt sector at the witness depth")
    zoom.set_xlim(-13, -4)
    zoom.set_ylim(19, 38)
    zoom.set_title("Turn without projected split")
    for c in d.bore:
        plan.plot(*d.world(np.column_stack([c(u), 0 * u]))[:, :2].T, color=dark, lw=2)
    net = grid(s, [u, [0.0, 1.0], [1.0]])[:, :, 0]
    plan.plot(*net[:, 1, :2].T, color=teal, lw=3)
    plan.axhline(d.origin[1], color=dark)
    plan.fill_between(
        [net[:, :, 0].min(), net[:, :, 0].max()],
        d.origin[1],
        net[:, :, 1].min(),
        color=teal,
        alpha=0.12,
    )
    plan.scatter(*PROBE[:2], color=red, s=40)
    plan.set_aspect("equal")
    plan.set_title("First hit on through sketch")
    plan.set_xlabel("X (mm)")
    plan.set_ylabel("Y (mm)")
    w = np.r_[0, s.cut, np.linspace(s.cut, 1, 12)[1:]]
    for i, x, color in [(1, 0, teal), (1, 1, gold), (2, 0, "#83bdbe"), (2, 1, dark)]:
        coords = [u[::5], r[::5], w]
        coords[i] = [x]
        X = grid(s, coords).squeeze(i)
        view.plot_surface(
            *np.moveaxis(X, -1, 0),
            color=color,
            alpha=0.67,
            linewidth=0.16,
            edgecolor="#28455c",
            rstride=1,
            cstride=1,
        )
    view.set_box_aspect((10, 20, 48))
    view.view_init(21, -47)
    view.set(
        xlabel="X",
        ylabel="Y",
        zlabel="Z",
        title="Local volume only • two fitted cut walls",
    )
    fig.suptitle(
        "Sketch-driven spline space   /   red: former jump sample   •   amber: artificial transition",
        fontsize=15,
    )
    for ext in ["png", "pdf"]:
        fig.savefig("sector." + ext, dpi=165)


if __name__ == "__main__":
    draw(Space(parse(*fixture()), 1.0))
