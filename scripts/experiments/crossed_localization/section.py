"""Paired section from the fields, without nodal stress recovery."""

import sys
import numpy as np
from profiles import Y, load, iga


def sample(name):
    fem = load(name)
    p = np.load("probes.npz")
    # Both cuts are in front of the through hole. Mask the void using the
    # lower and upper monotone branches before looking up FEM elements.
    xz = p["xz"]
    ends = np.array([p["sides"][0, :2], p["sides"][p["sides"][:, 0].argmax(), :2]])
    i = np.argmax(xz[:, 0])
    bottom = np.vstack((ends[0], xz[: i + 1], ends[1]))
    top = np.vstack((ends[0], xz[i + 1 :][::-1], ends[1]))
    for branch in [bottom, top]:
        assert np.all(np.diff(branch[:, 0]) >= 0)
    x, z = np.meshgrid(np.linspace(-15, 37, 1041), np.linspace(21, 40, 381))
    mask = (z <= np.interp(x, *bottom.T)) | (z >= np.interp(x, *top.T))
    for j, y in enumerate(Y):
        xyz = np.column_stack((x[mask], np.full(mask.sum(), y), z[mask]))
        f = np.full(x.shape, np.nan)
        q = f.copy()
        f[mask] = fem(xyz, strict=False)
        q[mask] = iga(xyz)
        q[~np.isfinite(f)] = np.nan
        print(name, y, "geometric mask misses", np.isnan(f[mask]).sum(), flush=True)
        for key, a in [("IGA", q), ("FEM", f)]:
            k = np.nanargmax(a)
            print(key, np.nanmax(a), x.flat[k], z.flat[k])
        np.savez_compressed(f"{name}-cut{j}.npz", x=x[0], z=z[:, 0], f=f, q=q, y=y)


if __name__ == "__main__":
    sample(sys.argv[1])
