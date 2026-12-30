"""Recompute the finite orientation comparison without either solver."""

import argparse
import csv
import io
import math
from pathlib import Path

from ledger import TET, read, validate
from turned import ANGLES, checked_force, model

FAMILIES = ("native_uniform", "native_edges", "uniform", "graded")
COLUMNS = (
    "angle_deg",
    "family",
    "spacing_mm",
    "status",
    "parents",
    "spans",
    "unknowns",
    "energy_Nmm",
    "change_from_previous_pct",
    "relative_to_0_pct",
    "spread_above_0p5_pct",
    "reason",
)


def checked(data):
    if data["failed"] or [a["angle"] for a in data["completed"]] != list(ANGLES):
        raise ValueError("unresolved or missing orientation")
    plans = {}
    for result in data["completed"]:
        angle = result["angle"]
        case = model(f"turn_{angle}".replace(".", "_"))
        nominal = result["host_volume"]
        forces = result["areas"]
        if not (
            set(forces) == set(case["sets"])
            and all(math.isfinite(v) and v > 0 for v in forces.values())
        ):
            raise ValueError("invalid or missing cap area")
        items = result["records"]
        if any(r["method"] not in ("IGA", TET) for r in items):
            raise ValueError("unknown method")
        for method in ("IGA", TET):
            validate(case, method, [r for r in items if r["method"] == method], nominal)
        by_grid = {}
        for r in items:
            if "refused" in r and "skipped" in r:
                raise ValueError("duplicate refusal status")
            if r["method"] == "IGA":
                family, size = r["resolve"], r["spacing"]
                if "energy" in r:
                    if r["solver"] != "parents" or min(r["spans"], r["parents"]) <= 0:
                        raise ValueError("not a native solution")
                    checked_force(r, forces["TOP"])
            else:
                family, size = ("graded" if r["graded"] else "uniform"), r["size"]
                if not (
                    forces.keys() == r["area"].keys()
                    and all(
                        abs(r["area"][k] / v - 1) <= 1e-6 for k, v in forces.items()
                    )
                ):
                    raise ValueError("different FEM load area")
            by_grid[family, size] = r
        plans[angle] = by_grid
    return plans


def table(data):
    experiments = checked(data)
    original = experiments[0]
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(COLUMNS)

    def fmt(x):
        return "" if x is None else format(x, ".10g")

    for angle, by_grid in experiments.items():
        previous = {}
        if by_grid.keys() != original.keys():
            raise ValueError("inconsistent plans")
        for family, size in sorted(
            original, key=lambda k: (FAMILIES.index(k[0]), -k[1])
        ):
            row = by_grid[family, size]
            base = original[family, size].get("energy")
            work = row.get("energy")
            other = previous.get(family)
            change = spread = flag = None
            if work is not None:
                status = "solved"
                if base is not None:
                    spread = 100 * (work / base - 1)
                    flag = abs(spread) > 0.5
                if other is not None:
                    change = 100 * (work / other - 1)
                previous[family] = work
            else:
                status = "refused" if "refused" in row else "skipped"
            writer.writerow(
                (
                    angle,
                    family,
                    size,
                    status,
                    row.get("parents"),
                    row.get("spans"),
                    row.get("unknowns"),
                    fmt(work),
                    fmt(change),
                    fmt(spread),
                    flag,
                    row.get(status),
                )
            )
    return stream.getvalue()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations", type=Path)
    p.add_argument("csv", type=Path)
    args = p.parse_args()
    text = table(read(args.observations))
    with args.csv.open("x") as f:
        f.write(text)
