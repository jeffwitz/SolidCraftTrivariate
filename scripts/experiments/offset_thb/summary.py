"""Equal-grid pairs and predeclared free-component budgets."""

import json
from pathlib import Path
import numpy as np
import check
from assess import OLD, reference
from run import require


def improves(a, b):
    return a["reaction_error"] < b["reaction_error"] and all(
        a["profiles"][j]["vm"] < b["profiles"][j]["vm"] for j in (0, 2)
    )


def compare(solves, a, b):
    comparisons = []
    for q in (6, 9):
        x, y = (solves[f"{stem}q{q}"] for stem in (a, b))
        comparisons.append(
            dict(
                order=q, count_delta=x["free"] / y["free"] - 1, improves=improves(x, y)
            )
        )
    return comparisons


def main():
    _, _, fem = reference()
    prior = json.loads(
        require(
            OLD / "metrics.json",
            "5f824752e2855f5fb9ddbd4457c7a06df18fcc417dff8aa0d3a7c1d717d58d8c",
        )
    )
    solves, checks = {}, {}
    stats = {}
    data = {}
    for label, folder in [("grid", Path(".")), ("depth", Path("depth"))]:
        stats[label] = {}
        for q in (6, 9):
            form = json.loads((folder / f"form{q}.json").read_text())
            form["couple_s"] = float((folder / f"couple{q}.txt").read_text())
            stats[label][q] = form
    for arm in ("bulk", "offset"):
        for k in [0, 1, 2, 3, "Y"]:
            folder = Path("depth") if k == "Y" else Path(".")
            name = arm + str(k)
            if not k:
                for q in (6, 9):
                    solves[name + "q" + str(q)] = prior["U" + arm + str(q)]
                continue
            pair = []
            for q in (6, 9):
                tag = f"{name}q{q}"
                solves[tag] = json.loads((folder / (tag + "-score.json")).read_text())
                pair.append(solves[tag])
                data[tag] = np.load(folder / (tag + "-tensor.npy"))
            change = check.sensitivity(
                data[name + "q6"], data[name + "q9"], *(z["energy"] for z in pair)
            )
            checks[name] = dict(
                sensitivity=change,
                passed=change["passed"]
                and all(
                    z["profiles_pass"] and z["seams_pass"] and z["base_pass"]
                    for z in pair
                ),
            )
    primary = compare(solves, "offset3", "offset0")
    budgets = {}
    for i in (1, 2):
        a, b = f"offset{i}", f"bulk{i + 1}"
        rows = compare(solves, a, b)
        near = all(abs(r["count_delta"]) <= 0.05 for r in rows)
        budgets[a] = dict(
            bare=b,
            checks=rows,
            eligible=near,
            win=near and checks[a]["passed"] and all(r["improves"] for r in rows),
        )
    depth_benefit = all(
        solves[f"offsetYq{q}"]["profiles"][i]["vm"]
        < solves[f"bulkYq{q}"]["profiles"][i]["vm"]
        for i in [0, 2]
        for q in [6, 9]
    )
    info = dict(
        depth_benefit=depth_benefit,
        marks=json.loads(Path("depth/marks.json").read_text()),
        fem=fem,
        forms=stats,
        solves=solves,
        checks=checks,
        budgets=budgets,
        primary=primary,
        primary_pass=checks["offset3"]["passed"]
        and all(r["improves"] for r in primary),
    )
    print(info["primary_pass"], budgets, checks)
    Path("metrics.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    np.savez_compressed("stresses.npz", **data)


if __name__ == "__main__":
    main()
