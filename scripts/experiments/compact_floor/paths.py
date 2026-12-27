"""One-sided values at the same physical stations as the independent 102-chart study."""

import csv
import json
from pathlib import Path
import numpy as np
from spline import point
from study import material


def atlas(body, level):
    charts = []
    offset = 0
    for P, grid, tag, _ in material(body, level, 5):
        charts.append((P, np.arange(offset, offset + len(P)), grid, tag))
        offset += len(P)
    return charts, offset


def main():
    body = json.loads(Path("compact.body.json").read_text())
    with open("stress-paths.csv", "w", newline="") as out:
        table = csv.writer(out)
        table.writerow(
            [
                "support",
                "origin",
                "distance_mm",
                "x_mm",
                "y_mm",
                "z_mm",
                "model",
                "sides",
                "min_VM_MPa",
                "max_VM_MPa",
            ]
        )
        for label, ref in [("side", "high"), ("remote", "remote-fine")]:
            paths = json.loads(Path(ref + ".report.json").read_text())["paths"]
            for level in [None, 0, 1, 2, 3]:
                if level is not None:
                    charts, n = atlas(body, level)
                    u = np.load(f"new-{label}-{level}-q5.npz")["v"]
                    assert u.shape == (n, 3)
                for name, stations in zip(
                    ["old-edge", "round-contact"], paths, strict=True
                ):
                    for row in stations:
                        x = row["at"]
                        if level is None:
                            data = row["values"]
                        else:
                            data = point(charts, u, x, 70000, 0.33)["values"]
                        v = [r["vm"] for r in data]
                        distance = np.linalg.norm(np.subtract(stations[0]["at"], x))
                        table.writerow(
                            [
                                label,
                                name,
                                round(distance, 6),
                                *x,
                                "102" if level is None else f"24-L{level}",
                                len(v),
                                min(v),
                                max(v),
                            ]
                        )


if __name__ == "__main__":
    main()
