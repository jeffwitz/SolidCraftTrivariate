"""Re-evaluate both exact-knot copies at both sets of material addresses."""

import argparse
import math
from pathlib import Path
import numpy as np

from ledger import read
from shoulder import launch, REACH


STEMS = ("original-5-interior-3-endpoints", "original-5-boundary-3-endpoints")
QUANTITIES = ("stress", "displacement")


def records(field):
    return field["points"] + field["inside"] + field["direct"]


def addresses(rows):
    return [[p["parent"], *p["uvw"]] for p in rows]


def raw(knots):
    return [read(knots / f"{n}.json") for n in STEMS]


def solve(tool, knots, out):
    fields = raw(knots)
    both = addresses(records(fields[0]) + records(fields[1]))
    out.mkdir()
    for name, field in zip(STEMS, fields, strict=True):
        launch(
            tool,
            knots / f"{name}.body.json",
            {key: field[key] for key in ["resolve", "spacing"]},
            field["order"],
            out / f"{name}.json",
            addresses=both,
        )


def components(points, key):
    return np.array([p[key] for p in points])


def gap(a, b, key):
    x, y = components(a, key), components(b, key)
    if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError(f"{key}: inconsistent vectors")
    return float(np.max(abs(x - y))), np.isclose(x, y, rtol=1e-7, atol=1e-8)


def compare_rows(first, second, *, require_address):
    kept = []
    for left, right in zip(first, second, strict=True):
        if not math.dist(left["at"], right["at"]) <= REACH:
            raise ValueError("the two material probes differ in space")
        kept.append(left["parent"] == right["parent"])
    if require_address and not all(kept):
        raise ValueError("different parent under explicit addressing")
    result = {"different_parents": len(kept) - sum(kept)}
    for key in QUANTITIES:
        largest, matches = gap(first, second, key)
        result["max_" + key] = largest
        result["mismatched_" + key] = int((~matches).sum())
        # A derivative across the seam has a separate value on each side.
        # The displacement must still agree, irrespective of the address.
        if not matches[kept].all() or (key == "displacement" and not matches.all()):
            raise ValueError(f"different {key} at matching material addresses")
    return result


def compare(knots, out):
    original = raw(knots)
    controlled = raw(out)
    a, b = map(records, original)
    both = addresses(a + b)
    report = {"coordinate_only": compare_rows(a, b, require_address=False)}
    for idx, (before, again) in enumerate(zip(original, controlled, strict=True)):
        for key in ["spacing", "resolve", "order", "knots", "degrees", "free", "spans"]:
            if before[key] != again[key]:
                raise ValueError(f"paired study changed {key}")
        queried = again["direct"]
        if again["addresses"] != both or addresses(queried) != both:
            raise ValueError("lost a one-sided observation")
        part = slice(idx * len(a), (idx + 1) * len(a))
        report[STEMS[idx]] = compare_rows(
            records(before), queried[part], require_address=True
        )
    report["direct"] = compare_rows(
        controlled[0]["direct"], controlled[1]["direct"], require_address=True
    )
    report["addresses"] = len(both)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", type=Path)
    parser.add_argument("knots", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    solve(args.tool.resolve(), args.knots, args.out)
    print(compare(args.knots, args.out))
