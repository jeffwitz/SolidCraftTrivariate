"""J3-R C5, geometry and isolated stiffness only. Run after the protocol freeze."""

from dataclasses import replace
from pathlib import Path
import sys
import json
import numpy as np
from cross_archive import FIXTURE
from profiles import read
from floor_matrix import stiffness
from floor_partition import Floor, area
from floor_quality import candidate
from src.exact.bernstein import Q


def study(f, frame):
    exact = area(f.outer) * sum(f.lengths)
    result = dict(
        area=str(area(f.outer)),
        volume=str(exact),
        layers=list(map(str, f.lengths)),
        tests={},
    )
    for key in "HAEBC":
        panels, geo = candidate(f, key)
        rows = [stiffness(f, panels, q, frame) for q in (6, 9)]
        for item in rows:
            if abs(item["volume"] / float(exact) - 1) > 1.0e-10:
                raise ValueError("volume")
        geo["orders"] = rows
        geo["stable"] = (
            max(
                abs(rows[0][m]["condition"] / rows[1][m]["condition"] - 1)
                for m in ["raw", "scaled"]
            )
            <= 0.01
        )
        result["tests"][key] = geo
        h = result["tests"]["H"]
        geo["fewer"] = geo["hexes"] + geo["prisms"] < h["hexes"]
        for group in ("whole", "caps"):
            geo[group]["improved"] = geo[group]["upper"] <= h[group]["lower_strict"]
        geo["stiffness_improved"] = all(
            r[m]["condition"] < o[m]["condition"]
            for m in ("raw", "scaled")
            for r, o in zip(rows, h["orders"])
        )
        print(
            key,
            geo["hexes"],
            geo["prisms"],
            geo["whole"]["upper"],
            geo["caps"]["upper"],
            rows[-1]["free"],
            *(round(rows[-1][m]["condition"], 2) for m in ("raw", "scaled")),
            geo["stable"],
            flush=True,
        )
    return result


def main(root):
    src = read(FIXTURE)
    runs = [
        ("C5", src, np.eye(3)),
        ("motion", src.moved(Q(1, 2)), np.roll(np.eye(3), 1, axis=0)),
        (
            "depth",
            replace(src, floor=src.floor - (src.bounds[3] - src.floor) / 8),
            np.eye(3),
        ),
    ]
    for name, obj, frame in runs:
        print(name, flush=True)
        f = Floor(obj, name == "C5")
        record = study(f, frame)
        if name == "C5":
            base = record
        if name == "motion":
            for k, rec in record["tests"].items():
                orig = base["tests"][k]
                for r, b in zip(rec["orders"], orig["orders"]):
                    for m in ("raw", "scaled"):
                        if abs(r[m]["condition"] / b[m]["condition"] - 1) > 1.0e-8:
                            raise ValueError("motion")
                if abs(rec["whole"]["sample"] / orig["whole"]["sample"] - 1) > 1.0e-10:
                    raise ValueError("motion")
        (root / (name + ".json")).write_text(
            json.dumps(record, indent=2, allow_nan=False, default=lambda v: v.item())
            + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main(Path(sys.argv[1]))
