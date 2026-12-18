"""Direct station samples before and after common quadrature."""

from pathlib import Path
import sys
import numpy as np
from assess_nitsche import plot_windows
from model import FEM


def compare(folder):
    prev = (
        Path(__file__).resolve().parents[3]
        / "docs/results/nitsche-crossed-fem/curves.npz"
    )
    with (
        np.load(prev) as p,
        np.load(folder / "curves.npz") as data,
        np.load(FEM / "probes.npz") as probe,
    ):
        np.testing.assert_array_equal(p["FEM"], data["FEM"])
        x = probe["xyz"][:, 0]
        ys = [
            ("FEM P5", data["FEM"][:, 0], "#193657", "-"),
            ("One-sided quadrature", p["2-9-2"][:, 0], "#cb5b22", "--"),
            ("Common quadrature", data["2-9-2"][:, 0], "#008575", "-"),
        ]
    plot_windows(folder / "comparison.png", x, ys)


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
