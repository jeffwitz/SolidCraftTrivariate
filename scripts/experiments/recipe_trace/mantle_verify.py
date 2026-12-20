"""NumPy-only replay: point fields, two independent verdicts and jump comparisons."""

from collections import Counter
from pathlib import Path
import json
import sys
import numpy as np
from cubic_verify import samples, compare, error, check, classify


def verdicts(row, fit, name, mask, ref, pts, item, tally):
    n = name[0]
    y = fit[name][0][mask]
    for key, field in ref.items():
        compare(row[key], fit[name], field, mask, pts)
    for tag, a, b in [("N", "N0", "N1"), ("L", "L4", "L5")]:
        lo, hi = ref[a][0][mask], ref[b][0][mask]
        spread = error(lo, hi)
        check(item["spread"][tag]["tensor"], spread)
        base = fit[n + "0"][0][mask]
        v0 = classify(spread, y, base, hi)
        if row[tag + "gate"] != v0:
            raise ValueError((name, tag, "baseline"))
        tally[tag, "baseline"][v0] += 1
        if name[1] not in "de":
            continue
        parent = fit[n + {"d": "c", "e": "s"}[name[1]]][0][mask]
        vp = classify(spread, y, parent, hi)
        joint = "fail" if "fail" in (v0, vp) else v0
        if row[tag + "parent"] != vp or row[tag + "joint"] != joint:
            raise ValueError((name, tag, "parent"))
        tally[tag, "parent"][vp] += 1
        tally[tag, "joint"][joint] += 1
        if tag == "N":
            delta = [error(parent, r) - error(y, r) for r in (lo, hi)]
            gain = row["gain"]
            check(delta, [gain[a], gain[b]])
            if (
                gain["resolved"] != (spread <= 0.05)
                or gain["lower"] != (spread <= 0.05 and min(delta) > 0)
                or gain["separated"] != (spread <= 0.05 and min(delta) > spread)
            ):
                raise ValueError((name, tag, "comparison to both graded FEM levels"))


def verify(folder):
    scores = json.loads((folder / "scores.json").read_text())
    sites = np.load(folder / "sites.npz")
    old = np.load(folder / "fem.npz")
    xyz = sites["xyz"]
    np.testing.assert_array_equal(xyz, old["xyz"])
    labels = np.unique(sites["group"])
    panels = ["old", "fresh", "reserve"]
    if (
        np.unique(xyz, axis=0).shape != (4896, 3)
        or len(labels) != 8
        or set(sites["panel"]) != set(panels)
    ):
        raise ValueError("incomplete sites")
    names = {k + f for k in "HA" for f in "0csde"}
    tally = {
        (tag, test): Counter()
        for tag in "NL"
        for test in ("baseline", "parent", "joint")
    }
    for load in "PU":
        ref = {"L" + k: (old[load + k], old[load + k + "u"]) for k in "45"}
        ref.update({k: samples(folder, k + load, xyz) for k in ("N0", "N1")})
        fit = {n: samples(folder, n + load + "6-stress", xyz) for n in names}
        alt = {n: samples(folder, n + load + "4-stress", xyz)[0] for n in names}
        for panel in panels:
            for group in labels:
                item = scores[load][panel][group]
                mask = (sites["panel"] == panel) & (sites["group"] == group)
                if mask.sum() != item["n"] or set(item["results"]) != names:
                    raise ValueError((load, panel, group))
                for name, row in item["results"].items():
                    check(
                        row["order"]["tensor"],
                        error(alt[name][mask], fit[name][0][mask]),
                    )
                    verdicts(row, fit, name, mask, ref, xyz[mask], item, tally)
        whole = scores[load]["whole"]
        for name in sorted(names):
            if name[1] not in "de":
                continue
            q = name + load + "6"
            run = json.loads((folder / (q + ".json")).read_text())
            new = whole[name]
            check(
                new["response"],
                run["energy"] if load == "P" else abs(run["reaction"][2]),
            )
            j = json.loads((folder / (name[0] + "-jumps.json")).read_text())[q]
            for key, record in j.items():
                check(new["traction_rms_mpa"][key], record["traction_rms_mpa"])
            parent = whole[name[0] + ("c" if name[1] == "d" else "s")]
            if new["free"] != run["free"] or new["free"] - parent["free"] != 3 * 442:
                raise ValueError(q)
            for tag, control in [("0", whole[name[0] + "0"]), ("parent", parent)]:
                below = (
                    j["mantle"]["traction_rms_mpa"]
                    < control["traction_rms_mpa"]["mantle"]
                )
                if below != new["target"]["mantle_vs_" + tag]:
                    raise ValueError(q)
    for test, counts in tally.items():
        if sum(counts.values()) != (480 if test[1] == "baseline" else 192):
            raise ValueError(test)
        print(*test, dict(counts))
    print("960 baseline, 384 parent and 384 joint verdicts match")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
