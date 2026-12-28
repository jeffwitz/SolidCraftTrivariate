"""Compare every frozen probe against an independently meshed solid."""

import sys
from pathlib import Path
import numpy as np
from tet import basis, recheck


def reference(path, points):
    with np.load(path) as a:
        cells, r, excess = recheck(points, a["X"], a["T"])
        assert np.all(excess < 1e-9), path
        return float(a["energy"]), (basis(r)[0][:, None, :] @ a["U"][cells])[:, 0]


def report(root, path, finer=False):
    with np.load(path.with_suffix(".6.npz")) as a:
        p = a["P"]
    name = path.name.split(".")[0]
    print(name, len(p))
    target = 1.4 if finer else 2
    e, u = reference(root / f"{name}-{target}.npz", p)

    def compare(key, energy, disp):
        print(
            key,
            f"{energy:.10g}",
            f"{100 * abs(energy / e - 1):.5f}",
            f"{100 * np.linalg.norm(disp - u) / np.linalg.norm(u):.5f}",
        )

    for h in (1.6, 1.4) if finer else (4, 3, 2):
        compare(f"T{h}", *reference(root / f"{name}-{h}.npz", p))
    for h in (3, 2) if finer else (6, 4, 3):
        with np.load(path.with_suffix(f".{h}.npz")) as a:
            assert np.allclose(p, a["P"], rtol=0, atol=1e-10)
            compare(f"C{h}", a["energy"], a["U"])


if __name__ == "__main__":
    for body in sys.argv[2:]:
        report(Path(sys.argv[1]), Path(body))
        report(Path(sys.argv[1]), Path(body), True)
