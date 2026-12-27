"""Account for every displacement difference using only stored fields."""

from pathlib import Path
import sys
import numpy as np
from plate import reference


def inspect(root, graded):
    with (
        np.load(graded) as g,
        np.load(root / "r3/counterbored_plate.body.local.3.npz") as prev,
    ):
        p = g["P"]
        assert p.shape == (320, 3) and np.allclose(p, prev["P"], rtol=0, atol=1e-10)
        values = {"original": prev["U"], "joint": g["U"]}
    _, fine = reference(root / "local-counterbored_plate-2.npz", p)
    _, values["FEM"] = reference(root / "local-counterbored_plate-2.4.npz", p)
    d = np.hypot(np.hypot(p[:, 0] - 10, p[:, 1] - 10) - 5, p[:, 2] - 5)
    print("field band count share_pct transverse_pct axial_pct")
    for name, u in values.items():
        delta = u - fine
        q = np.square(delta)
        bands = [d <= 1, (d > 1) & (d <= 5), d > 5]
        assert np.all(np.sum(bands, axis=0) == 1)
        for label, mask in zip(["near", "middle", "far", "all"], bands + [d >= 0]):
            partial = q[mask].sum(axis=0)
            print(
                name,
                label,
                int(mask.sum()),
                *(
                    f"{100 * v / q.sum():.4f}"
                    for v in [partial.sum(), partial[:2].sum(), partial[2]]
                ),
            )
        i = np.argmax(q.sum(axis=1))
        print("peak", name, i, *p[i], d[i], np.linalg.norm(delta[i]))
        print("relative_pct", name, 100 * np.linalg.norm(delta) / np.linalg.norm(fine))


if __name__ == "__main__":
    inspect(Path(sys.argv[1]), Path(sys.argv[2]))
