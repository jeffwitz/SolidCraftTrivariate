"""Independent tetrahedral FEM readback. Run under the NGSolve interpreter."""

from contextlib import chdir
import json
from pathlib import Path
import sys
import numpy as np
import fem
from reserve import checked, REF, RESULTS

DIGESTS = {
    4: "4d56a45beedd920f699c371da21b1f0cf55f25cb8bdfbee5e0a47b9f1176e897",
    5: "4db456b978825bb95ac0cd4390a17ca013262dee1677b937395cd18a6899d887",
}


def read(root, fit, u4, u5):
    for name in ["L4.msh", "L5.msh", "probes.npz", "P4.npy", "P5.npy"]:
        checked(fit / name)
    checked(
        REF / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    upath = RESULTS / "dirichlet-crossing/stresses.npz"
    checked(upath, "2f1269454ad49ad3a9c14e83268a68186b41271944694c8fb0846dcfb0248f01")
    old = np.load(REF / "stresses.npz")
    old_u = np.load(upath)["Uref"]
    xyz = np.load(root / "sites.npz")["xyz"]
    original = old["xyz"].reshape(-1, 3)
    np.testing.assert_array_equal(old["xyz"], np.load(fit / "probes.npz")["xyz"])
    all_points = np.vstack([original, xyz.reshape(-1, 3)])
    check = {}
    tensors = {}
    for order, folder in [(4, u4), (5, u5)]:
        path = folder / "platen-fem.npy"
        checked(path, DIGESTS[order])
        tag = f"P{order}"
        with chdir(fit):
            mesh, _, g = fem.system(tag)
        sites = mesh(*all_points.T)
        coords = fem.n.CF((fem.n.x, fem.n.y, fem.n.z))
        if (sites["nr"] < 0).any():
            raise ValueError("outside tetrahedral reference")
        err = np.linalg.norm(coords(sites) - all_points, axis=1).max()
        ref = np.column_stack([sites[k][len(original) :] for k in ("x", "y", "z")])
        bary = min(ref.min(), (1 - ref.sum(1)).min())
        check[f"L{order}"] = dict(max_inverse_mm=err, min_barycentric=bary)
        if err >= 1.0e-6 or bary <= 1.0e-10:
            raise ValueError(("imprecise inverse or tied rim probe", check))
        for load, vec in [("P", fit / (tag + ".npy")), ("U", path)]:
            key = load + str(order)
            g.vec.FV().NumPy()[:] = np.load(vec)
            values = fem.stress(g, True)(sites).reshape(-1, 3, 3)
            if not np.isfinite(values).all():
                raise ValueError("nonfinite FEM data")
            if load == "P" or order == 5:
                baseline = old[tag] if load == "P" else old_u
                check[key] = abs(
                    values[: len(original)].reshape(baseline.shape) - baseline
                ).max()
                if check[key] >= 1.0e-7:
                    raise ValueError(("FEM recovery failed", key, check[key]))
            tensors[key] = values[len(original) :].reshape(*xyz.shape, 3)
    print(check, flush=True)
    np.savez_compressed(root / "fem.npz", xyz=xyz, **tensors)
    (root / "fem.json").write_text(json.dumps(check, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    fem.n.SetNumThreads(3)
    read(*(Path(p).resolve() for p in sys.argv[1:]))
