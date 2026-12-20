"""Independent P/U controls on the two admitted floor-graded tetrahedral meshes."""

from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
from rim_control import n, system, RESULTS, probes, ReadGmsh, stress
from axial_fem import displacement


def prior(root, fit, u4, u5):
    displacement(root, fit, u4, u5)
    old = np.load(RESULTS / "axial-floor-fem/fem.npz")
    fields = np.load(root / "fem.npz")
    for k in old:
        np.testing.assert_allclose(fields[k][: len(old[k])], old[k], atol=1e-8, rtol=0)


def solve(root, tag):
    rows = json.loads((root / "selection.json").read_text()).values()
    levels = {row["tag"]: row for row in rows if "tag" in row}
    if (
        set(levels) != {"N0", "N1"}
        or levels[tag]["mesh_sha256"]
        != sha256((root / (tag + ".msh")).read_bytes()).hexdigest()
    ):
        raise ValueError("not selected")
    with n.TaskManager():
        system(root, tag, record_field=True)


def replay(root):
    """Recover all graded point files directly from meshes and solution vectors."""
    xyz = np.load(root / "sites.npz")["xyz"]
    for tag in ("N0", "N1"):
        record = json.loads((root / (tag + ".json")).read_text())
        path = root / (tag + ".msh")
        if sha256(path.read_bytes()).hexdigest() != record["mesh_sha256"]:
            raise ValueError("mesh drift")
        mesh = n.Mesh(ReadGmsh(str(path)))
        mp, info = probes(mesh, xyz)
        space = n.FESpace([n.H1(mesh, order=2, dirichlet="base")] * 3)
        g = n.GridFunction(space)
        for load in "PU":
            path = root / (tag + load + "-vector.npy")
            if sha256(path.read_bytes()).hexdigest() != record[load]["vector_sha256"]:
                raise ValueError("vector drift")
            g.vec.FV().NumPy()[:] = np.load(path)
            with np.load(root / (tag + load + ".npz")) as fields:
                np.testing.assert_array_equal(xyz, fields["xyz"])
                np.testing.assert_array_equal(
                    stress(g, True)(mp).reshape(-1, 3, 3), fields["near"]
                )
                np.testing.assert_array_equal(
                    np.column_stack([c(mp).ravel() for c in g.components]), fields["u"]
                )
            print(tag + load, len(xyz), info)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    n.SetNumThreads(4)
    if len(sys.argv) == 5:
        prior(*(Path(x).resolve() for x in sys.argv[1:]))
    elif sys.argv[2] == "--replay":
        replay(Path(sys.argv[1]))
    else:
        solve(Path(sys.argv[1]), sys.argv[2])
