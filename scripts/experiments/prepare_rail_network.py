"""Discover oriented two-layer components from certified boundary rails."""

import argparse, json
from pathlib import Path
from itertools import product
from trace_component import component
from rail_network import generate
from check_network_faces import audit


def discover(body, cells):
    oriented = {}
    for c in cells:
        rails = c["rails"]
        if not rails:
            continue
        common = set.intersection(*(set(map(tuple, r)) for r in rails))
        eligible = []
        for axis, hi in common:
            if c["domain"][axis] != ([0.5, 1] if hi else [0, 0.5]):
                continue
            if not any(
                r["region"]["parent"] == c["native_parent_id"]
                and r["region"]["axis"] == axis
                and r["region"]["upper"] == hi
                for r in body["boundary_regions"]
            ):
                continue
            eligible.append((axis, hi))
        if not eligible:
            continue
        if len(eligible) != 1:
            raise ValueError("ambiguous layer")
        axis, hi = eligible[0]
        name = c["native_parent_id"]
        if name in oriented:
            if oriented[name] != (axis, hi):
                raise ValueError("inconsistent layer")
            continue
        for other, (a, sign) in component(body, name, axis).items():
            value = a, hi if sign == 1 else not hi
            if oriented.setdefault(other, value) != value:
                raise ValueError("overlapping layers")
    if not oriented:
        raise ValueError("no eligible component")
    for i, c in enumerate(cells):
        name = c["native_parent_id"]
        if name not in oriented:
            continue
        a, hi = oriented[name]
        bounds = c["domain"][a]
        if bounds not in ([0, 0.5], [0.5, 1]):
            raise ValueError("not a two-layer component")
        if bounds[int(hi)] != int(hi):
            continue
        for (axis, side), normal in c["rails"]:
            if tuple(normal) != (a, hi):
                raise ValueError("unsupported rail ordering")
            if c["domain"][axis][int(side)] != int(side) or any(
                f["parent"] == name and f["axis"] == axis and f["upper"] == side
                for l in body["interfaces"]
                for f in (l["first"], l["second"])
            ):
                raise ValueError("shared side trace")
        yield i, a, int(not hi)


def prepare(body, solution):
    cells = solution["sampled_cells"]
    layers = list(discover(body, cells))
    for c in cells:
        c["probe_weights"] = [1] * 27
    for i, a, flip in layers:
        cells[i]["probe_weights"] = [
            1 + (flip - x[a]) ** 2 for x in product([0, 0.5, 1], repeat=3)
        ]
    exact = {}
    rows = dict(generate(body, solution, exact))
    if not rows:
        raise ValueError("empty correction")
    report = audit(body, solution, rows, exact)
    report["untreated"] = [
        i for i, c in enumerate(cells) if c["rails"] and i not in rows
    ]
    return layers, rows, report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    body = json.loads((args.study / "feature.json").read_text())["body"]
    solution = json.loads((args.study / "solution/result.json").read_text())
    layers, rows, report = prepare(body, solution)
    args.destination.mkdir(parents=True, exist_ok=False)
    with (args.destination / "rows").open("x") as out:
        for row in layers:
            print(*row, file=out)
    with (args.destination / "network").open("x") as out:
        for i, data in rows.items():
            print(i, *data, file=out)
    print(json.dumps(report))
