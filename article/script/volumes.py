"""Figs. 1 and 7: render archived rational geometry and one-sided field samples."""

from style import RESULTS, INK, sheet, panel, key, save
from matplotlib.colorbar import ColorbarBase
from matplotlib.colors import Normalize
import cross_view
import turn_view
from jumps import recover
from space import load


def image(fig, i, rgb):
    ax = fig.add_axes([0.004 + 0.50 * i, 0.13, 0.492, 0.76])
    ax.imshow(rgb, interpolation="none")
    ax.axis("off")


def solid():
    fig = sheet(3.47)
    records = cross_view.geometry(RESULTS / "recipe-cross-web/after.jsonl.gz")
    for i, title in enumerate(
        ["Fitted mesh of the stock", "Cut surfaces, stock hidden"]
    ):
        panel(fig, 0.012 + 0.5 * i, 0.94, "AB"[i], title)
        image(fig, i, cross_view.render(records, bool(i), (1250, 966)))
    labels = [
        ("Through", "through"),
        ("Blind", "lateral"),
        ("Floor", "floor"),
        ("Round", "round"),
        ("Bevel", "bevel"),
    ]
    key(
        fig,
        [(s, cross_view.COLORS[tag]) for s, tag in labels]
        + [("Intersection", cross_view.RED, "line")],
        y=0.062,
    )
    save(fig, "01-solid")


def walls():
    field = recover(load(), RESULTS / "recipe-turn-thb/Tq6.npz")
    x, lines, depth, vm = turn_view.wall_samples(field)
    fig = sheet(3.5)
    panel(fig, 0.012, 0.94, "A", "Local level and span edges")
    panel(fig, 0.512, 0.94, "B", "Wall stress, von Mises (MPa)")
    image(fig, 0, turn_view.scene(x, depth, lines))
    image(fig, 1, turn_view.scene(x, vm))
    key(fig, [(f"L{i}", c) for i, c in enumerate(turn_view.LEVELS)], y=0.062, x=0.245)
    ax = fig.add_axes([0.565, 0.085, 0.39, 0.03])
    bar = ColorbarBase(
        ax,
        cmap=turn_view.VM,
        norm=Normalize(0, turn_view.LIMIT),
        orientation="horizontal",
        extend="max",
    )
    bar.set_ticks([0, 2, 4, 6, 8])
    bar.ax.tick_params(colors=INK, length=1.2, pad=2)
    save(fig, "07-walls")


if __name__ == "__main__":
    solid()
    walls()
