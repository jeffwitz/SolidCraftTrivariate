"""Postprocessing only: no FEM field in the assembly process."""

from collections import defaultdict
import json
from pathlib import Path
import sys
import numpy as np
import experiment
from domain_fit import collar, retained
import coupling
from traces import jumps, measure, summary, evaluate
from model import quad
from compare import score, reference, vm, diff


def faces(f, u):
    groups = defaultdict(list)
    t, w = quad(4, 2)
    for (i, a, b), cell in f.parts.items():
        for d in range(3):
            prev = [i, a, b]
            prev[d] -= 1
            if not d:
                prev[d] %= len(f.joins)
            if tuple(prev) not in f.parts:
                continue
            left = f.parts[tuple(prev)]
            x, J, s, g = evaluate(left, np.insert(t, d, 1.0, axis=1), u)
            y, _, r, h = evaluate(cell, np.insert(t, d, 0.0, axis=1), u)
            if d:
                name = "radial" if d == 1 else "depth"
            elif f.rk[a] >= 0.5:
                name = "outer"
            elif f.joins[i][0]:
                name = "smooth"
            else:
                before = f.s.spans[i - 1].points
                after = f.s.spans[i].points
                extremum = (before[-1][0] - before[-2][0]) * (
                    after[1][0] - after[0][0]
                ) < 0
                name = "tips" if extremum else "corners"
            groups[name].append(measure((x, s, g), (y, r, h), J, d, False, w))
    return {k: summary(np.array(arr)) for k, arr in groups.items()}


def profile(f, u, xyz):
    p = xyz.reshape(-1, 3)
    groups, t = coupling.locate(f, p)
    sigma = np.empty((len(p), 3, 3))
    error = 0.0
    for key, ids in groups.items():
        x, _, sigma[ids], _ = evaluate(f.parts[key], t[ids], u)
        error = max(error, abs(x - p[ids]).max())
    assert error < 1e-7
    return sigma.reshape(*xyz.shape, 3), float(error)


def assess(folder, base, runs=experiment.runs):
    xyz, s, ref = reference()
    m, rm, ties, section, j, depth = base
    report = {}
    curves = {"FEM": vm(s)}
    last = None
    for level, q, surface, factors in runs:
        rear, nodes, charts = retained(m, rm, level)
        f = collar(section, j, depth, level == 2)
        for k in factors:
            tag = f"{level}-{q}-{k}"
            data = np.load(folder / (tag + ".npz"))
            ua, ub = np.split(data["u"], [len(nodes)])
            assert len(ub) == len(f.nodes) and len(ua) == data["rear"]
            info = {name: data[name].tolist() for name in data.files if name != "u"}
            sigma, info["probe_error"] = profile(f, ub, xyz)
            info["profiles"] = [
                score(xyz[a, b], sigma[a, b], s[a, b], b) for a, b in np.ndindex(2, 2)
            ]
            info["errors"] = {
                a: info[a] / ref[a] - 1 for a in ("energy", "volume", "area")
            }
            info["bulk_work_defect"] = abs(
                (info["bulk"] + info["tie_energy"]) / info["energy"] - 1
            )
            js = faces(f, ub)
            other, inside = jumps(rear, charts, ua)
            js["retained"] = summary(other)
            if len(inside):
                js["retained_new"] = summary(inside)
            js.update(coupling.check(ties, charts, f, ua, ub))
            info["jumps"] = js
            info["passes"] = dict(
                global_balance=max(info["residual"], info["imbalance"]) < 1e-8,
                geometry=max(abs(info["errors"][a]) for a in ("volume", "area"))
                <= 0.001
                and info["match"] < 1e-7,
                energy=abs(info["errors"]["energy"]) <= 0.01,
                stress=all(a["passed"] for a in info["profiles"]),
                jumps=all(
                    max(v["maxima"][:2]) <= 1e-5 and v["maxima"][2] <= 1e-7
                    for v in js.values()
                ),
                tie_gap=max(js[a]["maxima"][3] for a in ("cap", "rear")) <= 1e-7,
            )
            curves[tag] = vm(sigma)
            if q == 9 and k != "spring":
                ed = abs(info["energy"] / report[last]["energy"] - 1)
                pd = [
                    diff(curves[tag][a, b], curves[last][a, b])
                    for a, b in np.ndindex(2, 2)
                ]
                info["sensitivity"] = dict(previous=last, energy=ed, profiles=pd)
                info["passes"]["sensitivity"] = bool(ed < 0.002 and max(pd) < 0.02)
            last = tag
            report[tag] = info
            print(
                tag,
                info["passes"],
                [round(a["vm"], 5) for a in info["profiles"]],
                flush=True,
            )
    folder.joinpath("metrics.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    np.savez(folder / "curves.npz", **curves)


if __name__ == "__main__":
    assess(Path(sys.argv[1]), experiment.prepare())
