"""Rebuild all available split menus from the audited native span stream."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys
import numpy as np
from bounds import evidence
from inventory import load
from topology import faces
from readback import parent_values

ROOT = Path(__file__).resolve().parents[3] / "docs/results/curved-hex-inventory"


def menu(c):
    if c["map_class"] != "regular":
        return []
    scale = [
        (b - a) / (r - left) for (a, b), (left, r) in zip(c["domain"], c["source"])
    ]
    net = np.asarray(c["net"], object).reshape(*(d + 1 for d in c["degrees"]), 4)
    _, plans = evidence(net, scale, c["domain"] == c["source"])
    return [n for n, b in plans if b <= 50]


def run(name):
    folder = ROOT / name

    def ledger(key):
        return list(
            map(json.loads, (folder / (key + ".jsonl")).read_text().splitlines())
        )

    body = json.loads(Path(name + ".json").read_text())["body"]
    parents = {p["id"]: p for p in body["parents"]}
    cells = list(map(load, Path(name + ".tsv").read_text().splitlines()))
    xyz = []
    for c, r in zip(cells, ledger("cells"), strict=True):
        for key in ("native_parent_id", "map_class", "domain", "source", "degrees"):
            if json.loads(json.dumps(c[key], default=str)) != r[key]:
                raise ValueError(key)
        xyz.append(
            parent_values(
                parents[c["native_parent_id"]],
                np.array(c["domain"], float),
                [np.linspace(0, 1, 3)] * 3,
            )[0].reshape(3, 3, 3, 3)
        )
    links, _ = faces(body, cells)
    if json.loads(json.dumps(links)) != ledger("links"):
        raise ValueError("ledger")

    def face(f):
        i, k, s = f
        return xyz[i].take(2 * s, axis=k)

    flips = []
    for a, b, swap in links:
        p, q = face(a), face(b)
        if swap:
            q = q.swapaxes(0, 1)
        valid = [
            (i, j)
            for i in [1, -1]
            for j in [1, -1]
            if np.max(np.linalg.norm(p - q[::i, ::j], axis=2)) <= 1e-7
        ]
        if len(valid) != 1:
            raise ValueError(("trace", a, b, valid))
        flips.append(valid[0])
    with ProcessPoolExecutor(4) as pool:
        plans = list(pool.map(menu, cells, chunksize=8))
    for options, r in zip(plans, ledger("cells")):
        if (list(options[0]) if options else None) != r["proofs"]["50"].get("n"):
            raise ValueError("first choice")
    points = np.vstack([np.asarray(p["controls"], float) for p in parents.values()])
    diag = np.linalg.norm(np.ptp(points[:, :3] / points[:, 3:], axis=0))
    data = dict(
        plans=plans,
        flips=flips,
        diag=diag,
        centres=[x[1, 1, 1].tolist() for x in xyz],
        faces=[face(a)[1, 1].tolist() for a, _, _ in links],
    )
    Path(name + "-menus.json").write_text(json.dumps(data))


if __name__ == "__main__":
    run(sys.argv[1])
