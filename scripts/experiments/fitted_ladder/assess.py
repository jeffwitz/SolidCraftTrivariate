"""Frozen independent P5 station comparison after the fitted solves."""

import json
import sys
from pathlib import Path
import numpy as np
from space import Mesh, build
from compare import score, reference, diff, vm
from sampling import inverse
from traces import at, jumps, summary


def profiles(m, charts, u, xyz, owner, uv):
    x = xyz.reshape(-1, 3)
    s = np.empty((len(x), 3, 3))
    for i in np.unique(owner):
        ok = owner == i
        xx, s[ok], _ = at(charts[i], uv[ok], u)
        assert abs(x[ok] - xx).max() < 1e-8
    return s.reshape(*xyz.shape, 3)


def assess(folder, name, graded=False):
    xyz, s, ref = reference()
    m = Mesh(name)
    params = inverse(m, xyz.reshape(-1, 3))
    if graded:
        name += "-graded"
    tags = {}
    output = {}
    previous = None
    for level, q in (
        [(4, 6), (4, 9)] if graded else [(0, 6), (1, 6), (2, 6), (3, 6), (3, 9)]
    ):
        tag = f"{name}-{level}-{q}"
        path = folder / "fields" / f"{tag}.npz"
        if not path.exists():
            break
        info = np.load(path)
        u = info["u"]
        r = {k: float(info[k]) for k in info.files if k != "u"}
        nodes, charts = build(m, level)
        assert len(u) == len(nodes)
        sigma = profiles(m, charts, u, xyz, *params)
        r["energy_error"] = abs(r["energy"] / ref["energy"] - 1)
        r["base_pass"] = bool(
            r["energy_error"] <= 0.01
            and max(r["imbalance"], r["residual"]) < 1e-8
            and all(abs(r[k] / ref[k] - 1) <= 0.001 for k in ["volume", "area"])
        )
        r["profiles"] = [
            score(xyz[a, b], sigma[a, b], s[a, b], b) for a, b in np.ndindex(2, 2)
        ]
        r["stress_pass"] = all(t["passed"] for t in r["profiles"])
        j, h = jumps(m, charts, u)
        r["original"] = summary(j)
        if len(h):
            r["knots"] = summary(h)
        r["jump_pass"] = all(
            t[0] <= 1e-5 and t[1] <= 1e-5 and t[2] <= 1e-7
            for t in [
                v["maxima"] for v in [r["original"]] + ([r["knots"]] if len(h) else [])
            ]
        )
        r["worst_pair"] = list(m.faces)[r["original"]["worst"]]
        print(
            tag,
            r["energy_error"],
            [
                (round(t["vm"], 5), round(t["error"], 5), round(t["motion"], 4))
                for t in r["profiles"]
            ],
            r["original"],
            r["worst_pair"],
            r.get("knots"),
            flush=True,
        )
        if q == 9:
            t = dict(
                energy=abs(r["energy"] / tags[f"{name}-{level}-6"]["energy"] - 1),
                profiles=[
                    diff(vm(sigma[a, b]), vm(previous[a, b]))
                    for a, b in np.ndindex(2, 2)
                ],
            )
            t["passed"] = t["energy"] < 0.002 and max(t["profiles"]) < 0.02
            r["stability"] = t
            r["passed"] = all(
                [r["base_pass"], r["stress_pass"], r["jump_pass"], t["passed"]]
            )
            print(t, flush=True)
        previous = sigma
        tags[tag] = r
        output.update({tag: sigma, tag + "-orig": j, tag + "-knots": h})
        (folder / f"{name}.json").write_text(
            json.dumps(tags, indent=2, allow_nan=False) + "\n"
        )
    np.savez(folder / f"{name}.npz", xyz=xyz, reference=s, **output)


if __name__ == "__main__":
    for name in sys.argv[2:]:
        assess(Path(sys.argv[1]), name)
