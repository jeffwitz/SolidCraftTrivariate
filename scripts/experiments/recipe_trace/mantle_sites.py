"""Append the reserve panel; replay both independent mesh pairs at all sites."""

import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from reserve import RESULTS

ORACLE = RESULTS / "floor-oracle"


def sites():
    from axial_sites import stations, Floor, FIXTURE, read

    frozen = stations(
        Floor(read(FIXTURE), archive=True),
        (0.137, 0.283, 0.619, 0.869),
        (0.43, 0.74),
        0.68,
        (2.58, 3.42, 5.76, 6.22, 7.64, 7.86),
    )
    frozen["panel"] = np.full(len(frozen["xyz"]), "reserve")
    with np.load(ORACLE / "sites.npz") as prev:
        result = {k: np.concatenate([prev[k], x]) for k, x in frozen.items()}
    if len(result["xyz"]) != 4896 or cKDTree(result["xyz"]).query_pairs(1e-8):
        raise ValueError("incomplete or overlapping panels")
    return result


def match(root, name):
    with np.load(root / name) as obs, np.load(ORACLE / name) as prior:
        if set(obs) != set(prior):
            raise ValueError("mismatched fields")
        for k in prior:
            np.testing.assert_allclose(
                obs[k][: len(prior[k])], prior[k], atol=1.0e-8, rtol=0
            )


def fem(root, sweep):
    from rim_control import n, probes, ReadGmsh, stress
    from axial_fem import displacement

    for line in (ORACLE / "FEM-INPUTS").read_text().splitlines():
        digest, name = line.split()
        if sha256((sweep / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    n.SetNumThreads(3)
    displacement(
        root,
        sweep / "opening-fit",
        sweep / "cartesian-band-control/mesh4",
        sweep / "dirichlet-crossing",
    )
    match(root, "fem.npz")
    info = json.loads((root / "fem.json").read_text())
    xyz = np.load(root / "sites.npz")["xyz"]
    graded = sweep / "floor-oracle"
    for tag in ("N0", "N1"):
        mesh = n.Mesh(ReadGmsh(str(graded / (tag + ".msh"))))
        points, info[tag] = probes(mesh, xyz)
        space = n.FESpace([n.H1(mesh, order=2, dirichlet="base")] * 3)
        field = n.GridFunction(space)
        for load in "PU":
            key = tag + load
            field.vec.FV().NumPy()[:] = np.load(graded / (key + "-vector.npy"))
            u = np.column_stack([c(points).ravel() for c in field.components])
            near = stress(field, True)(points).reshape(-1, 3, 3)
            np.savez_compressed(root / (key + ".npz"), xyz=xyz, u=u, near=near)
            match(root, key + ".npz")
    print(info)
    (root / "fem.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve()
    if len(sys.argv) == 2:
        np.savez_compressed(root / "sites.npz", **sites())
    else:
        fem(root, Path(sys.argv[2]).resolve())
