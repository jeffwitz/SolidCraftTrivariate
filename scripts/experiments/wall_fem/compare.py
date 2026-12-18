"""Frozen-station comparison with direct stress and interface diagnostics."""

import json
from pathlib import Path
import numpy as np
from model import FEM, ROOT, OUT, Model, check
from elasticity import vm
from enrich import active
from sampling import profiles, inverse, jumps


def reference():
    report = Path(__file__).resolve().parents[3] / "docs/results"
    for line in (report / "physical-thb/fem.sha256").read_text().splitlines():
        digest, name = line.split()
        check(FEM / name, digest)
    path = ROOT / "matched-five/tensor.npz"
    check(
        path,
        json.loads((report / "mixed-matched-five/metrics.json").read_text())[
            "tensor_sha256"
        ],
    )
    s = np.load(path)["sigma"]
    xyz = np.load(FEM / "probes.npz")["xyz"]
    assert (
        np.linalg.norm(vm(s) - np.load(FEM / "P5-probes.npy")) / np.linalg.norm(vm(s))
        < 1e-9
    )
    return xyz, s, json.loads((FEM / "P5.json").read_text())


def diff(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def score(x, sigma, target, offset):
    u = vm(sigma)
    t = vm(target)
    i = u.argmax()
    j = t.argmax()
    err = diff(u, t)
    peak = abs(u[i] / t[j] - 1)
    dist = np.linalg.norm(x[i] - x[j])
    same = bool((x[i, 0] < 10) == (x[j, 0] < 10))
    return dict(
        vm=err,
        tensor=diff(sigma, target),
        peak=u[i],
        ref=t[j],
        error=peak,
        motion=dist,
        same=same,
        xyz=x[i].tolist(),
        winner=x[j].tolist(),
        passed=bool(
            err <= 0.05 and peak <= 0.05 and (offset or (same and dist <= 0.75))
        ),
    )


def one(name, q, m, ref):
    cfg = np.load(OUT / f"{name}{q}.npz")
    v = cfg["v"]
    parts = []
    if len(v):
        for k in range(2):
            A = active(k, q, int(name[1]))
            n = A.shape[1]
            parts.append(A @ v[:n])
            v = v[n:]
        assert len(v) == 0
    data = np.load(OUT / f"f{q}.npz")
    meta = {k: float(cfg[k]) for k in ["free", "energy", "residual", "imbalance"]}
    meta.update(volume=float(data["volume"]), area=float(-data["f"].sum()))
    meta["base_pass"] = bool(
        abs(meta["energy"] / ref["energy"] - 1) <= 0.01
        and max(meta["imbalance"], meta["residual"]) < 1e-8
        and all(abs(meta[k] / ref[k] - 1) <= 0.001 for k in ["volume", "area"])
    )
    return cfg["u"], parts, meta


def go():
    xyz, s, ref = reference()
    m = Model()
    x = xyz.reshape(-1, 3)
    names = (
        [("raw", 13), ("lift", 13)] + [(f"L{k}q", 13) for k in range(4)] + [("L3q", 9)]
    )
    u, e, meta = zip(*(one(name, q, m, ref) for name, q in names))
    u = np.array(u)
    tags = [f"{name}{q}" for name, q in names]
    result = profiles(m, x, u, inverse(m, x), e).reshape(len(u), *s.shape)
    data = jumps(m, u, e)
    rows = {}
    for i, (tag, r) in enumerate(zip(tags, meta)):
        r["profiles"] = [
            score(xyz[a, b], result[i, a, b], s[a, b], b) for a, b in np.ndindex(2, 2)
        ]
        for k in ["all", "wall_edge", "reentrant_mid", "chart_order"]:
            mask = [
                k == "all" or int(row[k]) == int(k != "chart_order") for row in m.ledger
            ]
            r[k] = np.max(data[i, mask], axis=0).tolist()
        r["jump_pass"] = bool(np.all(np.array(r["all"]) <= [1e-5, 1e-5, 1e-7]))
        r["stress_pass"] = all(t["passed"] for t in r["profiles"])
        print(
            tag,
            r["free"],
            r["energy"],
            r["all"],
            [
                (round(t["vm"] * 100, 2), round(t["peak"], 3), round(t["motion"], 2))
                for t in r["profiles"]
            ],
            flush=True,
        )
        rows[tag] = r
    stability = dict(
        energy=abs(meta[-1]["energy"] / meta[-2]["energy"] - 1),
        profiles=[
            diff(vm(result[-1, a, b]), vm(result[-2, a, b]))
            for a, b in np.ndindex(2, 2)
        ],
    )
    stability["passed"] = (
        stability["energy"] < 0.002 and max(stability["profiles"]) < 0.02
    )
    print(stability)
    np.savez(
        OUT / "compare.npz", xyz=xyz, reference=s, fields=result, jumps=data, tags=tags
    )
    (OUT / "metrics.json").write_text(
        json.dumps(
            dict(
                fields=rows,
                orders=stability,
                passed=stability["passed"]
                and all(meta[-2][k] for k in ["jump_pass", "stress_pass", "base_pass"]),
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    go()
