"""Select a pair before solving, using only cost, geometry and strict owners."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import math
import sys
import numpy as np
from scipy.spatial import cKDTree
from rim_control import n, rebuild, probes, ReadGmsh, opening_size, RESULTS


SIZES = (7, 9, 12, 16, 21, 27, 34, 42)


def sizing(guide, h):
    floor, back = guide["limits"]
    tree = cKDTree(guide["wire"])
    if not back > floor:
        raise ValueError("invalid extrusion")

    def size(dim, tag, x, y, z, lc):
        r = tree.query((x, z))[0]
        d = math.hypot(r, y - floor)
        a = math.hypot(r, max(0, floor - y, y - back))
        return min(
            opening_size(0.38, 3.55, x, y, z), h + 0.31 * d, 0.55 + 2 * h + 0.38 * a
        )

    return size


def check(root, file):
    mesh = n.Mesh(ReadGmsh(str(file)))
    points = np.load(root / "sites.npz")
    mp, info = probes(mesh, points["xyz"])
    volume = n.Integrate(1, mesh, order=6)
    area = n.Integrate(1, mesh, definedon=mesh.Boundaries("end"), order=6)
    prior = json.loads((RESULTS / "recipe-dirichlet/P4.json").read_text())
    base = n.Integrate(1, mesh, definedon=mesh.Boundaries("base"), order=6)
    if (
        base <= 0
        or max(abs(volume / prior["volume"] - 1), abs(area / prior["area"] - 1))
        > 1.0e-4
    ):
        raise ValueError("domain mismatch")
    coords = n.CF((n.x, n.y, n.z))
    sites = mp.copy()
    v = []
    for r in np.eye(4)[:, :3]:
        for name, val in zip(("x", "y", "z"), r):
            sites[name] = val
        v.append(coords(sites).copy())
    diameter = np.maximum.reduce(
        [np.linalg.norm(a - b, axis=1) for a, b in combinations(v, 2)]
    )
    if not (diameter > 0).all():
        raise ValueError("invalid owner size")
    return dict(**info, volume=volume, area=area, base=base), diameter


def choose(root, step):
    guide = np.load(root / "guide.npz")
    records = {}
    fine = None
    for k in SIZES:
        if (fine is None and k > 27) or (fine is not None and 100 * k < 145 * fine):
            continue
        file = root / f"h{k}.msh"
        item = records[k] = dict(h=k / 100)
        try:
            nodes, tets = rebuild(
                step, file, k / 100, True, sizing=sizing(guide, k / 100)
            )
            item.update(
                nodes=nodes,
                tets=tets,
                mesh_sha256=sha256(file.read_bytes()).hexdigest(),
            )
            if nodes > 360000:
                raise ValueError("node cap")
            if fine is not None and tets >= records[fine]["tets"]:
                raise ValueError("not coarser")
            loc, diameter = check(root, file)
            item.update(loc)
        except ValueError as exc:
            item["refused"] = str(exc)
        else:
            item["tag"] = tag = "N1" if fine is None else "N0"
            file.replace(root / (tag + ".msh"))
            np.save(root / (tag + "-diameter.npy"), diameter)
            if fine is None:
                fine = k
        (root / "selection.json").write_text(
            json.dumps(records, indent=2, allow_nan=False) + "\n"
        )
        print(k, item, flush=True)
        if item.get("tag") == "N0":
            return
    raise ValueError("no eligible mesh pair")


if __name__ == "__main__":
    n.SetNumThreads(3)
    choose(Path(sys.argv[1]), Path(sys.argv[2]))
