"""Frozen distance labels, signed work and stability checks. No FEM reads."""

import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from ladder import greville
from probes import ARMS, grid
from material_intervals import require

NAMES = ("platen", "upper_bore", "base", "lower_bore", "rest")


def rectangle(xy, limits):
    left = xy - limits[:, 0]
    right = limits[:, 1] - xy
    clear = np.minimum(left, right)
    return np.where(
        clear.min(1) >= 0, clear.min(1), np.linalg.norm(np.minimum(clear, 0), axis=1)
    )


def distances(d, s):
    x, y, z = map(greville, s)
    xy = np.stack(np.meshgrid(x, y, indexing="ij"), axis=-1).reshape(-1, 2)
    top = rectangle(xy, d.box[:2] + np.array([d.radius, -d.radius]))
    foot = rectangle(xy, d.box[:2])
    bore = cKDTree(np.vstack([c(np.linspace(0, 1, 1025)) for c in d.bore])).query(xy)[0]
    return np.stack(
        [
            np.hypot(a.reshape(len(x), 1, len(y)), z[None, :, None] - h).ravel()
            for a, h in [(top, z[-1]), (bore, z[-1]), (foot, z[0]), (bore, z[0])]
        ],
        axis=-1,
    )


def label(dist, radius):
    return np.where(dist.min(1) <= radius, dist.argmin(1), len(NAMES) - 1)


def score(s, q):
    src = np.load(f"global{q}.npz")
    work, diag, top = src["work"], src["energy"], src["top"]
    for i, arm in enumerate(ARMS[1:], 1):
        work[:, :, i] += np.load(f"local-{arm}{q}.npy").reshape(-1, 3)
    valid = diag > diag.max() * 1e-11
    valid.reshape(len(s[0].c), len(s[2].c), len(s[1].c), 3)[:, 0] = False
    valid[top, 2] = False
    require(np.isfinite(diag).all() and np.isfinite(work).all(), "nonfinite work")
    out = np.zeros_like(work)
    out[valid] = work[valid] ** 2 / diag[valid, None]
    return out, valid


def groups(values, valid, dist):
    total = values.sum()
    result = {"total": total, "active_components": int(valid.sum())}
    for r in (1, 2, 3):
        ids = label(dist, r)
        stats = {}
        for k, name in enumerate(NAMES):
            v = values[ids == k]
            stats[name] = dict(
                count=int(valid[ids == k].sum()),
                components=(v.sum(axis=0) / total).tolist(),
                share=v.sum() / total,
            )
        result[str(r)] = stats
    return result


def main():
    _, _, t, _, s = grid()
    dist = distances(t.physical, s)
    arrays = {}
    metrics = {}
    xyz = [greville(a) for a in s]
    for q in (9, 6):
        work, valid = score(s, q)
        for i, arm in enumerate(ARMS):
            key = arm + str(q)
            metrics[key] = groups(work[:, :, i], valid, dist)
            arrays[key] = (
                work[:, :, i]
                .reshape(len(xyz[0]), len(xyz[2]), len(xyz[1]), 3)
                .transpose(0, 2, 1, 3)
            )
            print(
                key,
                metrics[key]["total"],
                [round(100 * z["share"], 4) for z in metrics[key]["2"].values()],
            )
    gates = {}
    for arm in ARMS:
        a, b = [arm + q for q in "69"]
        delta = abs(arrays[a] / arrays[a].sum() - arrays[b] / arrays[b].sum()).sum()
        zones = [metrics[k]["2"] for k in (a, b)]
        share = abs(zones[0]["platen"]["share"] - zones[1]["platen"]["share"])
        stable = bool(delta <= 0.05 and share <= 0.02)
        dominance = all(
            z["platen"]["share"]
            > max(0.5, 2 * (z["base"]["share"] + z["lower_bore"]["share"]))
            for z in zones
        )
        gates[arm] = dict(
            L1=delta, share_change=share, stable=stable, dominant=dominance
        )
    report = dict(
        metrics=metrics,
        gates=gates,
        passed=all(g["stable"] and g["dominant"] for g in gates.values()),
    )
    print(gates, report["passed"])
    Path("metrics.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("maps.npz", x=xyz[0], y=xyz[1], z=xyz[2], **arrays)


if __name__ == "__main__":
    main()
