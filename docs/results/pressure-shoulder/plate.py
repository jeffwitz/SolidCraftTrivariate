"""One fixed transfer using the previous locally graded tetrahedral pair."""

from pathlib import Path
import hashlib
import sys
import numpy as np
from evaluate import solve, compare

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "column-face-loads"))
from compare import reference


def plate(solver, root, out):
    path = root / "r3/counterbored_plate.body.json"
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "786f347b8a2cc4b749187c4e0db141698048be716ccf5b3955998c413a53d5d6"
    )
    with np.load(path.with_suffix(".local.3.npz")) as data:
        points = data["P"]
        assert len(points) == 320
    fine = reference(root / "local-counterbored_plate-2.npz", points)
    prev = reference(root / "local-counterbored_plate-2.4.npz", points)
    if not compare("T2.4", prev, fine):
        sys.exit("unstable reference")
    compare("T2", fine, fine)
    out.mkdir()
    P, res, dofs, F, imb = solve(solver, out, path, "both", plate=True)
    assert np.allclose(points, P, atol=1e-10, rtol=0)
    ok = compare(f"plate both {dofs} {F:.12g} {imb:.4g}", res, fine)
    if not (
        ok and abs(F / (np.pi * (5**2 - 2.75**2)) + 1) <= 1e-8 and 0 <= imb <= 1e-8
    ):
        sys.exit("plate gate failed")


if __name__ == "__main__":
    plate(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
