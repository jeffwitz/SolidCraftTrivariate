"""Count fixed categories locally. Pass timeline exports as positional arguments."""

import collections
import json
import math
import sys

OPERATIONS = "sketch extrude box cylinder fillet chamfer revolve sweep loft hole mirror pattern shell draft boolean".split()
CURVES = "arc line circle ellipse spline bspline nurbs bezier".split()


def kind(value, allowed):
    return value if isinstance(value, str) and value in allowed else "other"


def feature_key(f):
    what = kind(f.get("type"), OPERATIONS)
    if "operation" in f:
        what += " " + kind(f["operation"], ("cut", "join", "intersect", "new_body"))
    if "axis" in f:
        axis = f["axis"]
        direction = "other"
        if (
            isinstance(axis, list)
            and len(axis) == 3
            and all(type(v) in (float, int) and math.isfinite(v) for v in axis)
        ):
            active = [a for a, v in zip("xyz", axis) if v != 0]
            if active:
                direction = active[0] if len(active) == 1 else "oblique"
        what += " axis " + direction
    if f.get("type") == "sketch":
        p = f.get("plane", {})
        base = p.get("base", p)
        name = base.get("name") if base.get("type") == "origin" else None
        what += " on " + kind(name, ("XY", "YZ", "XZ", "ZX"))
        if p.get("type") == "offset":
            what += " offset"
    if f.get("type") == "extrude":
        what += " profiles " + kind(
            f.get("profiles", {}).get("type"), ("all", "selected")
        )
        what += " " + kind(
            f.get("extent", {}).get("direction"), ("positive", "negative", "symmetric")
        )
    return what


def census(paths):
    counts = collections.Counter()
    for path in paths:
        with open(path, encoding="utf-8") as source:
            data = json.load(source)
        seen = set()
        commands = data.get("script", data)["commands"]
        if not isinstance(commands, list):
            raise ValueError
        for command in commands:
            f = command.get("params", {}).get("feature")
            if not f:
                seen.add("command other")
                continue
            if f.get("suppressed"):
                continue
            key = feature_key(f)
            counts[key] += 1
            seen.add(key)
            if f.get("type") == "sketch":
                curves = collections.Counter(
                    kind(c.get("type"), CURVES)
                    for c in f.get("sketch", {}).get("curves", [])
                    if not c.get("construction")
                )
                for curve, n in curves.items():
                    counts[
                        "sketch curve "
                        + curve
                        + (" (several)" if curve == "circle" and n > 1 else "")
                    ] += 1
        counts.update("FILES WITH " + k for k in seen)
    return counts


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("Pass at least one SolidCraft timeline export.")
    try:
        counts = census(sys.argv[1:])
    except Exception:
        sys.exit("Unreadable or unsupported history. No counts emitted.")
    print("files", len(sys.argv) - 1)
    for k, n in sorted(
        counts.items(),
        key=lambda item: (item[0].startswith("FILES"), -item[1], item[0]),
    ):
        print(n, k)
