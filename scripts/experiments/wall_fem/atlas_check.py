"""Frozen finite comparison; not an input to automatic marking or assembly."""

import json
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
from compare import score, reference, diff, vm
from control import leaf_check, MAT, mech
from model import Model, quad
from sampling import face, inverse


def atlas_contacts(m):
    xyz = []
    t, _ = quad(4, 2)
    for r in m.ledger:
        i, j, d = (int(r[k]) for k in ("left", "right", "axis"))
        x, n, *_ = face(m, i, d, True, t)
        y, nn, *_ = face(m, j, d, False, t)
        assert np.min(np.abs((n * nn).sum(1))) > 1 - 1e-7
        xyz.append([x, y, n])
    assert len(xyz) == len(m.faces)
    return np.array(xyz).transpose(1, 0, 2, 3)


def audit(sol, ref, m, contact):
    x, y, n = contact
    ev = mech.evaluator(sol)
    a, b = [ev(p.reshape(-1, 3), MAT)[1].reshape(*p.shape, 3) for p in (x, y)]
    r = a - b
    maxima = np.column_stack(
        [
            np.linalg.norm(r, axis=(2, 3)).max(1),
            np.linalg.norm(np.einsum("ntij,ntj->nti", r, n), axis=2).max(1),
            np.linalg.norm(x - y, axis=2).max(1),
        ]
    )
    jumps = {}
    for key in ("all", "wall_edge", "reentrant_mid", "chart_order"):
        mask = [
            key == "all" or int(row[key]) == int(key != "chart_order")
            for row in m.ledger
        ]
        jumps[key] = dict(count=sum(mask), maxima=maxima[mask].max(0).tolist())
    leaves = leaf_check(sol)
    force = np.array(sol["applied_force_n"])
    imbalance = np.linalg.norm(force + sol["reaction_force_n"]) / np.linalg.norm(force)
    meta = {k: v for k, v in sol.items() if k not in ("coefficients", "thb", "seconds")}
    base = (
        abs(meta["strain_energy_n_mm"] / ref["energy"] - 1) <= 0.01
        and max(imbalance, meta["relative_residual"]) < 1e-8
        and all(
            abs(meta[k] / ref[j] - 1) <= 0.001
            for k, j in [("volume_mm3", "volume"), ("area_mm2", "area")]
        )
    )
    meta.update(
        imbalance=imbalance,
        base_pass=bool(base),
        atlas=jumps,
        leaves=leaves,
        jump_pass=bool(
            np.all(maxima <= [1e-5, 1e-5, 1e-7])
            and max(max(j["tensor"], j["traction"]) for j in leaves) <= 1e-5
        ),
    )
    return meta


def main(folder):
    assert __debug__
    m = Model()
    contact = atlas_contacts(m)
    xyz, s, ref = reference()
    inverse(m, xyz.reshape(-1, 3))
    models = []
    data = []
    results = []
    for tag in ("q6", "q8"):
        content = (folder / (tag + ".json")).read_bytes()
        sol = json.loads(content)
        models.append(sol)
        row = audit(sol, ref, m, contact)
        row.update(sha256=sha256(content).hexdigest(), profiles=[])
        results.append(row)
        data.append(mech.evaluator(sol)(xyz.reshape(-1, 3), MAT)[1].reshape(s.shape))
    for a, b in np.ndindex(2, 2):
        for item, field in zip(results, data):
            item["profiles"].append(score(xyz[a, b], field[a, b], s[a, b], b))
    for item in results:
        item["stress_pass"] = all(t["passed"] for t in item["profiles"])
    changes = [diff(vm(data[0][i, j]), vm(data[1][i, j])) for i, j in np.ndindex(2, 2)]
    e = abs(results[0]["strain_energy_n_mm"] / results[1]["strain_energy_n_mm"] - 1)
    summary = dict(
        orders=results,
        same_masks=models[0]["thb"] == models[1]["thb"],
        energy_change=e,
        profile_changes=changes,
        stability_pass=bool(e < 0.002 and max(changes) < 0.02),
    )
    (folder / "metrics.json").write_text(
        json.dumps(summary, allow_nan=False, indent=2) + "\n"
    )
    np.savez_compressed(folder / "profiles.npz", xyz=xyz, reference=s, fields=data)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
