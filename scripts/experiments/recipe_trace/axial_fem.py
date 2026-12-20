"""Re-read independent L4/L5 whole-body stresses and displacements."""

from pathlib import Path
import sys
import numpy as np
import fem
from rim_fem import read, strict_sites
from contextlib import chdir


def displacement(root, fit, u4, u5):
    read(root, fit, u4, u5)
    src = np.load(root / "fem.npz")
    fields = dict(src)
    x = src["xyz"]
    for order, folder in [(4, u4), (5, u5)]:
        tag = f"P{order}"
        with chdir(fit):
            mesh, _, g = fem.system(tag)
        sites = mesh(*x.T)
        strict_sites(mesh, fem.n.CF((fem.n.x, fem.n.y, fem.n.z)), sites, x)
        for load, path in [
            ("P", fit / (tag + ".npy")),
            ("U", folder / "platen-fem.npy"),
        ]:
            key = load + str(order)
            g.vec.FV().NumPy()[:] = np.load(path)
            np.testing.assert_allclose(
                fem.stress(g, True)(sites).reshape(-1, 3, 3),
                src[key],
                atol=1e-8,
                rtol=0,
            )
            fields[key + "u"] = np.column_stack(
                [c(sites).ravel() for c in g.components]
            )
    np.savez_compressed(root / "fem.npz", **fields)


if __name__ == "__main__":
    fem.n.SetNumThreads(3)
    displacement(*(Path(p).resolve() for p in sys.argv[1:]))
