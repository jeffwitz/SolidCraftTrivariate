"""Direct surface readback of the archived pressure solution and new lift."""

import sys
import json
from pathlib import Path
import numpy as np
import ngsolve as n
import fem
from target import D, P5


def main(src):
    mesh, V, g = fem.system("P5")
    top = mesh.Boundaries("end")

    def surface(f):
        return n.Integrate(f, mesh, definedon=top, order=8) / P5["area"]

    out = {}
    for tag, file in [
        ("pressure", src / "P5.npy"),
        ("uniform", Path("platen-fem.npy")),
    ]:
        g.vec.FV().NumPy()[:] = np.load(file)
        z = g.components[2]
        avg = surface(z)
        rms = np.sqrt(surface((z - D) ** 2))
        assert abs(avg / D - 1) < 1e-9
        if tag == "uniform":
            assert rms < 1e-9 * abs(D)
        out[tag] = dict(mean=avg, rms_about_target=rms)
        print(tag, out[tag])
    Path("top-fem.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
