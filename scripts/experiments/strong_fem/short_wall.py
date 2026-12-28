"""Separate sensitivity table for the frozen M5 short wall study."""

import csv
import numpy as np
from independent import read
from cycle_report import compare
from parts import part
from cycle_grid import make


def regions():
    groups = {"cycle": slice(48), "holes": slice(48, None), "six": slice(60, 66)}
    start = 48
    for i, loop in enumerate(part("M5")["loops"][1:]):
        end = start + 6 * len(loop)
        groups[f"hole{i + 1}"] = slice(start, end)
        start = end
    return groups


def measurements():
    for ref, labels in [
        ("fem-short", ["fem-probe-1.5", "uniform-8-8", "transfer-6-8", "short-6-8"]),
        (
            "fem-probe-1.5",
            ["short-6-8", "transfer-6-8", "uniform-8-8", "fem-probe-2.0"],
        ),
    ]:
        b = read("M5", ref)
        for label in labels:
            a = read("M5", label)
            row = compare("M5", label, a, b, regions())
            error = np.array(a["stress"]) - np.array(b["stress"])
            yield dict(
                reference=ref,
                **row,
                six_share_pct=100 * np.sum(error[60:66] ** 2) / np.sum(error[48:] ** 2),
            )


def footprint():
    initial, refined = [make("M5", 6, mode) for mode in ("transfer", "short")]
    assert initial.tiles == refined.tiles
    for i, (before, after) in enumerate(zip(initial.grids, refined.grids)):
        assert all(set(a) <= set(b) for a, b in zip(before, after))
        sizes = [(len(x) - 1) * (len(y) - 1) for x, y in (before, after)]
        yield dict(
            parent=initial.tiles[i]["id"], span=i, before=sizes[0], after=sizes[1]
        )


if __name__ == "__main__":
    cells = list(footprint())
    with open("footprint.csv", "w") as out:
        w = csv.DictWriter(out, fieldnames=cells[0], lineterminator="\n")
        w.writeheader()
        w.writerows(cells)
    rows = list(measurements())
    with open("short-wall.csv", "w") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
