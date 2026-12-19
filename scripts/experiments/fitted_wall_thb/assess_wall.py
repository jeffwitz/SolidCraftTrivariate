"""Read both traces and the held-out lines only after the ladder is solved."""

import json
from functools import lru_cache
from pathlib import Path
import numpy as np
from full_jet_field import Field
from paired import Walls
from domain import af
from ladder import NAMES
from run import ROOT, require
import check


def sampler(field, walls, U):
    mat = field.job["material"]
    nu = mat["poisson"]

    @lru_cache(maxsize=None)
    def evaluate(i, key):
        t = np.frombuffer(key, dtype=np.float64).reshape(-1, 3)
        c = field.cells[i]
        v, _, J = af.basis(c, t)
        x = v @ c["field_xyz"]
        ids, h, G = field.eval(i, x)
        if i in walls.active:
            index, extra, grad = walls.evaluate(i, t, J)
            ids = np.r_[ids, index]
            h = np.column_stack([h, extra])
            G = np.concatenate([G, grad], axis=1)
        u = U[:, ids, :]
        du = u.transpose(0, 2, 1)[:, None] @ G
        stress = (
            mat["young_mpa"]
            / (2 * (1 + nu))
            * (
                du
                + du.swapaxes(-1, -2)
                + np.eye(3)
                * np.trace(du, axis1=-1, axis2=-2)[:, :, None, None]
                * (2 * nu / (1 - 2 * nu))
            )
        )
        return x, h @ u, stress, J

    def solution(k):
        def sample(c, t, m):
            x, u, s, j = evaluate(
                c["index"], np.ascontiguousarray(t, dtype=float).tobytes()
            )
            return x, u[k], s[k], j

        return sample

    return solution


def main():
    field = Field()
    walls = Walls(field)
    tags = [(name, q) for name in NAMES for q in (6, 8)]
    U = np.stack([np.load(Path(name) / f"u{q}.npy") for name, q in tags])
    samples = sampler(field, walls, U)
    old = ROOT / "docs/results/opening-bevel-fit"
    metrics = json.loads(
        require(
            old / "metrics.json",
            "c6a121c763e0617ee97f0910f9a5e1153793442dfc56f14214639b237c0d87f1",
        )
    )
    require(
        old / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    ref = np.load(old / "stresses.npz")
    xyz = ref["xyz"]
    target = ref["P5"]
    if xyz.shape != (2, 2, 2224, 3):
        raise ValueError("incomplete probes")
    mat = field.job["material"]
    parents = {p["id"]: p for p in field.body["parents"]}
    data = {}
    raw = {}
    for k, (name, q) in enumerate(tags):
        sol = json.loads((Path(name) / f"q{q}.json").read_text())
        key = f"{name}{q}"
        s = check.probe_cells(
            parents, field.cells, xyz.reshape(-1, 3), mat, samples(k)
        ).reshape(target.shape)
        t = check.contacts(field.body, field.cells, samples(k), mat)
        if t["count"] != 2190 or not np.isfinite(s).all():
            raise ValueError("incomplete score")
        out = check.assess(key, sol, metrics["fem"][-1], xyz, s, target, t, [])
        if name != "base":
            out.update(
                {
                    p: sol[p]
                    for p in (
                        "gain",
                        "correction",
                        "identity_relative",
                        "identity_pass",
                    )
                }
            )
        print(
            key,
            out["energy"],
            t["tensor"],
            [float(r["vm"]) for r in out["profiles"]],
            flush=True,
        )
        raw[key] = s
        data[key] = out
        if q == 8:
            data[name + "_order"] = check.sensitivity(
                raw[name + "6"], s, data[name + "6"]["energy"], out["energy"]
            )
    Path("metrics.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    np.savez_compressed("stresses.npz", **raw)


if __name__ == "__main__":
    main()
