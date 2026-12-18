"""Summarize measured jumps on the original shell edge classes, never alter gates."""

import csv
import json
from pathlib import Path
import sys
import numpy as np
from space import ROOT, INPUT, read, check
from walls import inventory
from traces import summary


def labels(folder, name):
    file, digest = INPUT[name]
    path = ROOT / file
    check(path, digest)
    pts, cells, orders, right = read(path)
    dest = folder / (name + "-classes.csv")
    inventory(dest, pts, cells, orders, right, {}, {})
    with dest.open() as f:
        data = list(csv.DictReader(f))
    assert list(orders) == [
        tuple(int(r[k]) for k in ("left", "right", "axis")) for r in data
    ]
    masks = {
        col: np.array([bool(int(r[col])) for r in data])
        for col in ["wall_edge", "reentrant_mid"]
    }
    masks["other_than_reentrant_mid"] = ~masks["reentrant_mid"]
    for order in sorted(set(orders.values())):
        masks["native_C" + str(order)] = np.array(list(orders.values())) == order
    return masks


def collect(folder):
    info = {}
    for name in INPUT:
        mask = labels(folder, name)
        for suffix in ("", "-graded"):
            tag = name + suffix
            data = json.loads((folder / (tag + ".json")).read_text())
            assert len(data) == (2 if suffix else 5)
            with np.load(folder / (tag + ".npz")) as file:
                for key, r in data.items():
                    rows = file[key + "-orig"]
                    assert summary(rows) == r["original"]
                    info[key] = dict(
                        r, **{col: summary(rows[ok]) for col, ok in mask.items()}
                    )
    (folder / "metrics.json").write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    collect(Path(sys.argv[1]))
