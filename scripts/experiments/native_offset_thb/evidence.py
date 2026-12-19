"""Score only after all four solutions exist, using the original independent U FEM."""

import json
from pathlib import Path
import numpy as np
from native_domain import setup
from material_intervals import REF, require, chart, hit
from bands import Band
from couple import rule
from wall_cut import trace
from assess import assess, reference, preload, check


def containment(b, arcs, q):
    u, _ = rule(b.u.t, q)
    r, e = trace(b, arcs, u)
    require(abs(r).max() < 1 / 1024, "outside verified extension")
    # Check every angular station just to either side of the native wall,
    # and in the active radial interior. Independent X-graph classifier.
    pieces, _ = chart(arcs, [])
    for t, outside in [
        (r - 1e-6, False),
        (r + 1e-6, True),
        *((r + (b.end - r) * f, True) for f in [0.25, 0.5, 0.75, 1]),
    ]:
        x, z = b.plane(u, t, geom=True)[0].T
        lo, hi = hit(pieces, x)
        void = (z > lo) & (z < hi)
        require(np.all(void != outside), "fibre classification failed")
    return dict(
        rmin=r.min(), rmax=r.max(), max_residual=e, stations=len(u), checks=6 * len(u)
    )


def main():
    d, j, t, st = setup()
    require(
        np.array_equal(np.load("top6.npy"), np.load("top9.npy")), "top masks differ"
    )
    cuts = {
        q: [containment(Band(d, k), t.side, q) for k in (False, True)] for q in (6, 9)
    }
    xyz, truth, fem = reference()
    p = (xyz.reshape(-1, 3) - d.origin) @ d.axes.T
    bands = preload(d, xyz)[2]
    earlier = np.load(REF.parent / "offset-thb-dirichlet/stresses.npz")
    data = {}
    solves = {}
    checks = {}
    for arm in ["bulkY", "offsetY"]:
        for q in [6, 9]:
            tag = arm + "q" + str(q)
            assess(tag, st, j["material"], p, bands, xyz, truth, fem)
            data[tag] = np.load(tag + "-tensor.npy")
            s = solves[tag] = json.loads(Path(tag + "-score.json").read_text())
            # Report changes in the full tensor field, not just its VM norm.
            delta = data[tag] - earlier[tag]
            s["relative_tensor_change"] = (
                np.linalg.norm(delta.reshape(4, -1), axis=1)
                / np.linalg.norm(earlier[tag].reshape(4, -1), axis=1)
            ).tolist()
        pair = [solves[arm + "q" + str(q)] for q in (6, 9)]
        sens = check.sensitivity(
            data[arm + "q6"], data[arm + "q9"], *(a["energy"] for a in pair)
        )
        checks[arm] = dict(
            sensitivity=sens,
            passed=sens["passed"]
            and all(
                z["profiles_pass"] and z["seams_pass"] and z["base_pass"] for z in pair
            ),
        )
    result = dict(
        forms={q: json.loads(Path(f"form{q}.json").read_text()) for q in (6, 9)},
        cuts=cuts,
        charts=json.loads(Path("charts.json").read_text()),
        solves=solves,
        checks=checks,
        improves_primary=all(
            solves[f"offsetYq{q}"]["profiles"][i]["vm"]
            < solves[f"bulkYq{q}"]["profiles"][i]["vm"]
            for q in (6, 9)
            for i in [0, 2]
        ),
    )
    print(checks, result["improves_primary"])
    Path("metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("stresses.npz", **data)


if __name__ == "__main__":
    main()
