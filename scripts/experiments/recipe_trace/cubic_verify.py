"""NumPy-only cross-check from raw point arrays, without a solver or score imports."""

from collections import Counter
from pathlib import Path
import json
import sys
import numpy as np


def mises(t):
    xx, yy, zz = (t[:, j, j] for j in range(3))
    return np.sqrt(
        ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) / 2
        + 3 * (t[:, 0, 1] ** 2 + t[:, 1, 2] ** 2 + t[:, 2, 0] ** 2)
    )


def error(a, b):
    return np.sqrt(np.sum((a - b) ** 2) / np.sum(b**2))


def samples(root, name, xyz):
    with np.load(root / (name + ".npz")) as f:
        np.testing.assert_array_equal(f["xyz"], xyz)
        return f["near"], f["u"]


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0, equal_nan=False)


def compare(row, fit, ref, mask, pts):
    a, u = fit[0][mask], fit[1][mask]
    b, v = ref[0][mask], ref[1][mask]
    va, vb = mises(a), mises(b)
    i, j = np.argmax(va), np.argmax(vb)
    check(row["tensor"], error(a, b))
    check(row["vm"], error(va, vb))
    check(row["displacement"], error(u, v))
    check(row["peak_mpa"], va[i])
    check(row["fem_peak_mpa"], vb[j])
    check(row["peak_xyz"], pts[i])
    check(row["fem_peak_xyz"], pts[j])
    check(row["shift_mm"], np.sqrt(np.sum((pts[i] - pts[j]) ** 2)))


def classify(spread, y, base, b):
    if spread > 0.05:
        return "unresolved"
    for a, z, t in ((y, base, b), (mises(y), mises(base), mises(b))):
        d = error(a, t)
        if d > 0.10 or d > error(z, t) + 0.02:
            return "fail"
    return "pass"


def verify(oracle, folder):
    scores = json.loads((folder / "scores.json").read_text())
    sites = np.load(oracle / "sites.npz")
    xyz = sites["xyz"]
    old = np.load(oracle / "fem.npz")
    np.testing.assert_array_equal(old["xyz"], xyz)
    names = {k + f for k in "HA" for f in "0b1cs"}
    if xyz.shape != (3264, 3) or len(set(sites["group"])) != 8:
        raise ValueError("incomplete panel")
    count = 0
    for load in "PU":
        ref = {"L" + k: (old[load + k], old[load + k + "u"]) for k in "45"}
        ref.update({k: samples(oracle, k + load, xyz) for k in ("N0", "N1")})
        fit = {k: samples(folder, k + load + "6-stress", xyz) for k in names}
        for panel in ("old", "fresh"):
            tally = {"N": Counter(), "L": Counter()}
            direction = Counter()
            for group in sorted(set(sites["group"])):
                item = scores[load][panel][group]
                mask = (sites["panel"] == panel) & (sites["group"] == group)
                if mask.sum() != item["n"] or set(item["results"]) != names:
                    raise ValueError("incomplete comparison")
                for name, row in item["results"].items():
                    for key, data in ref.items():
                        compare(row[key], fit[name], data, mask, xyz[mask])
                    y = fit[name][0][mask]
                    base = fit[name[0] + "0"][0][mask]
                    for k, low, high in [("N", "N0", "N1"), ("L", "L4", "L5")]:
                        a, b = ref[low][0][mask], ref[high][0][mask]
                        spread = error(a, b)
                        check(item["spread"][k]["tensor"], spread)
                        verdict = classify(spread, y, base, b)
                        if verdict != row[k + "gate"]:
                            raise ValueError((load, panel, group, name, k))
                        tally[k][verdict] += 1
                        count += 1
                        if name.endswith("s") and k == "N" and spread <= 0.05:
                            for f in "0b1c":
                                ctrl = fit[name[0] + f][0][mask]
                                d = [error(y, m) - error(ctrl, m) for m in (a, b)]
                                direction[f, "lower on both"] += int(max(d) < 0)
                                direction[f, "lower by more than spread on both"] += (
                                    int(max(d) < -spread)
                                )
            print(load, panel, tally, dict(sorted(direction.items())))
    if count != 640:
        raise ValueError(count)
    print(count, "verdicts match")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
