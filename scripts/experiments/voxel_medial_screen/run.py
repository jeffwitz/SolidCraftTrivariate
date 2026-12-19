"""One screen per pinned geometry. No optimization against the hex audit."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from readback import parent_values
from voxel import shell, screen

RESULTS = Path(__file__).resolve().parents[3] / "docs/results"
GRIDS = [
    (0.4, (0.31, 0.43, 0.57)),
    (0.2, (0.31, 0.43, 0.57)),
    (0.2, (0.81, 0.93, 0.07)),
]


def rows(folder, key):
    return list(map(json.loads, (folder / (key + ".jsonl")).read_text().splitlines()))


def geometry(body, cells):
    parents = {p["id"]: p for p in body["parents"]}

    def evaluate(i, nodes):
        c = cells[i]
        d = np.array([[float(Fraction(t)) for t in r] for r in c["domain"]])
        return parent_values(parents[c["native_parent_id"]], d, nodes)

    return evaluate


def samples(evaluate, boundary):
    def cloud(h):
        for (i, k, s), region, _ in boundary:
            nodes = [np.linspace(0, 1, 9)] * 3
            nodes[k] = np.array([s])
            _, j = evaluate(i, nodes)
            counts = np.ceil(np.linalg.norm(j, axis=1).max(0) * 3 / h).astype(int)
            nodes = [
                np.linspace(0, 1, max(1, n) + 1) if axis != k else np.array([s])
                for axis, n in enumerate(counts)
            ]
            yield region, evaluate(i, nodes)[0]

    return cloud


def objects(evaluate, cells, folder):
    xyz = np.array(
        [evaluate(i, [np.linspace(0, 1, 3)] * 3)[0] for i in range(len(cells))]
    )
    actions = np.array(
        [c["proofs"]["50"].get("reason", c["proofs"]["50"]["action"]) for c in cells]
    )
    faces = []
    for (i, k, s), _, _ in rows(folder, "links"):
        faces.append(xyz[i].reshape(3, 3, 3, 3).take(2 * s, axis=k).reshape(9, 3))
    status = np.array(rows(folder, "status"))
    return [
        (xyz, actions, np.isin(actions, ["keep", "split"]), ("singular", "angle")),
        (np.array(faces), status, status == "match", ("conflict",)),
    ]


def compare(objects, wall, origin, h, data):
    result = {}
    details = {}
    p = data["points"]
    trees = {"union": cKDTree(p[data["seam"] | data["end"]]), "sheet": cKDTree(p)}
    for xyz, actions, controls, targets in objects:
        x = (xyz - origin) / h
        depth = h * wall.query(x[:, x.shape[1] // 2])[0]
        size = np.linalg.norm(np.ptp(xyz, axis=1), axis=1)
        cov = np.log(np.column_stack([size, depth + 0.2]))
        for t in targets:
            ids = np.flatnonzero(actions == t)
            if not len(ids) or controls.sum() < 10:
                raise ValueError("missing group")
            dist = np.linalg.norm(cov[ids, None] - cov[controls], axis=2)
            matches = np.flatnonzero(controls)[
                np.argsort(dist, axis=1, kind="stable")[:, :10]
            ]
            result[t] = dict(
                n=len(ids),
                controls=int(controls.sum()),
                median_match_distance=float(np.median(np.sort(dist, axis=1)[:, :10])),
            )
            details[t + "_targets"] = ids
            details[t + "_matches"] = matches
            for key, tree in trees.items():
                d = h * tree.query(x)[0].min(axis=1)
                details[t + "_" + key] = d
                for r in (1, 2, 3):
                    hit = d <= r
                    rate = float(hit[ids].mean())
                    matched = float(hit[matches].mean())
                    result[t][key + str(r)] = dict(
                        hits=int(hit[ids].sum()),
                        rate=rate,
                        raw=float(hit[controls].mean()),
                        matched=matched,
                        passes=rate >= 0.5
                        and rate - matched >= 0.15
                        and rate >= 1.5 * matched,
                    )
    return result, details


def run(name):
    folder = RESULTS / "curved-hex-inventory" / name
    stamp = json.loads((folder / "summary.json").read_text())
    raw = Path(name + ".json").read_bytes()
    if sha256(raw).hexdigest() != stamp["sha256"]:
        raise ValueError("wrong body")
    volume = json.loads((RESULTS / "opening-bevel-fit/material.json").read_text())[
        "orders"
    ][-1]["before" if name == "before" else "after"]
    body = json.loads(raw)["body"]
    cells = rows(folder, "cells")
    evaluate = geometry(body, cells)
    cloud = samples(evaluate, rows(folder, "boundary"))
    records = []
    for index, (h, phase) in enumerate(GRIDS):
        source, lookup, origin = shell(body, cloud, h, phase)
        stats, wall, data = screen(source, lookup, h, volume)
        print(name, index, stats, flush=True)
        groups, details = compare(
            objects(evaluate, cells, folder), wall, origin, h, data
        )
        print({t: v["union2"] for t, v in groups.items()}, flush=True)
        records.append(dict(h=h, phase=phase, stats=stats, groups=groups))
        np.savez_compressed(
            f"{name}-{index}.npz", origin=origin, h=h, **data, **details
        )
    Path(name + "-medial.json").write_text(
        json.dumps(records, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    run(sys.argv[1])
