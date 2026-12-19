"""Post-solve readout. Keep the two archived native arms unchanged."""

import json
from pathlib import Path
import numpy as np
from assess import assess, check, preload, reference
from carriers import Cartesian
from material_intervals import REF, require
from native_domain import setup

ORDERS = (6, 9)


def verdict(solves, checks):
    arms = ("cartY", "offsetY")
    qualified = all(checks[a]["passed"] for a in arms)
    results = {}
    for a, b in (arms, arms[::-1]):
        pairs = [(solves[f"{a}q{q}"], solves[f"{b}q{q}"]) for q in ORDERS]
        local = qualified and all(
            x["profiles"][i]["vm"] < y["profiles"][i]["vm"]
            for x, y in pairs
            for i in (0, 2)
        )
        joint = local and all(
            x["reaction_error"] <= y["reaction_error"] for x, y in pairs
        )
        results[a] = dict(local=local, joint=joint)
    return results


def main():
    tags = [f"cartYq{q}" for q in ORDERS]
    require(
        all(Path(tag + ".npy").is_file() for tag in tags), "solve both orders first"
    )
    d, j, _, stage = setup()
    xyz, truth, fem = reference()
    p = (xyz.reshape(-1, 3) - d.origin) @ d.axes.T
    bands = []
    for clear, (guide, ids, t) in zip((False, True), preload(d, xyz)[2], strict=True):
        b = Cartesian(d, clear)
        np.testing.assert_array_equal(b.net, guide.net)
        bands.append((b, ids, t))
    archived = json.loads((REF.parent / "native-offset-thb/metrics.json").read_text())
    solves = archived["solves"]
    checks = archived["checks"]
    data = {}
    for tag in tags:
        assess(tag, stage, j["material"], p, bands, xyz, truth, fem, additive=True)
        data[tag] = np.load(tag + "-tensor.npy")
        s = solves[tag] = json.loads(Path(tag + "-score.json").read_text())
        require(
            s["free"] == solves["offsetY" + tag[-2:]]["free"] == 88307
            and len(s["seams"]) == 2,
            "unmatched control",
        )
    sens = check.sensitivity(*data.values(), *(solves[tag]["energy"] for tag in tags))
    checks["cartY"] = dict(
        sensitivity=sens,
        passed=sens["passed"]
        and all(
            solves[tag][gate]
            for gate in ("base_pass", "profiles_pass", "seams_pass")
            for tag in tags
        ),
    )
    result = dict(
        coupling={q: json.loads(Path(f"coupling{q}.json").read_text()) for q in ORDERS},
        solves=solves,
        checks=checks,
        wins=verdict(solves, checks),
    )
    print(checks["cartY"], result["wins"])
    Path("comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("cartesian.npz", **data)


if __name__ == "__main__":
    main()
