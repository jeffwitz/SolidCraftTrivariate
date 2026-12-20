"""Independent P/U controls on the two admitted floor-graded tetrahedral meshes."""

from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
from rim_control import n, system, RESULTS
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


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    n.SetNumThreads(4)
    if len(sys.argv) == 5:
        prior(*(Path(x).resolve() for x in sys.argv[1:]))
    else:
        solve(Path(sys.argv[1]), sys.argv[2])
