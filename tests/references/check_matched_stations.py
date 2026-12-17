"""Additional material-membership audit after scoring. Never edit the samples."""

import sys
from pathlib import Path
import numpy as np
from compare_mixed_fem import raster, save
from matched_five import inputs
from mixed_sections import read


def coverage(cells, points):
    x, y, z = points.T
    slack = np.full(len(x), -np.inf)
    count = 0
    for c in cells:
        a = np.array(c["field_xyz"])
        if a[:, 1].min() > y.max() or a[:, 2].min() > z.max():
            continue
        if c["field_degrees"] != [3, 2, 2]:
            raise ValueError("unexpected span")
        w = np.array(c["field_weights"])
        if np.ptp(w) / w.max() > 1e-14:
            raise ValueError("varying weights")
        a = a.reshape(4, 3, 3, 3)
        f = a[:, 0, 0, 0]
        g = a[:, 0, :, 1]
        h = a[:, :, 0, 2]
        if (
            max(
                abs(a[:, :, :, 0] - f[:, None, None]).max(),
                abs(a[:, :, :, 1] - g[:, None, :]).max(),
                abs(a[:, :, :, 2] - h[:, :, None]).max(),
                abs(np.diff(g, n=2)).max(),
                abs(np.diff(h, n=2)).max(),
            )
            > 1e-12
        ):
            raise ValueError("not a rectangular sweep")
        use = np.flatnonzero((x >= f[0]) & (x <= f[-1]))
        if not len(use):
            continue
        count += 1
        coeff = np.linalg.solve(
            np.vander(np.linspace(0, 1, 4), increasing=True),
            np.column_stack((f, g[:, 0], g[:, -1], h[:, 0], h[:, -1])),
        )
        # Check the derivative of the recovered cubic sweep over the whole interval.
        _, b, c, d = coeff[:, 0]
        if min(b, b + c, b + 2 * c + 3 * d) < -1e-11:
            raise ValueError("non-monotone sweep")
        xs, ids = np.unique(x[use], return_inverse=True)
        lo = np.zeros_like(xs)
        hi = np.ones_like(xs)
        for _ in range(56):
            mid = (lo + hi) / 2
            left = np.polynomial.polynomial.polyval(mid, coeff[:, 0]) < xs
            lo[left] = mid[left]
            hi[~left] = mid[~left]
        _, y1, y0, z0, z1 = (np.vander(mid, 4, increasing=True) @ coeff)[ids].T
        slack[use] = np.maximum(
            slack[use],
            np.minimum.reduce([y1 - y[use], y[use] - y0, z1 - z[use], z[use] - z0]),
        )
    return dict(
        stations=len(x),
        spans_checked=count,
        uncovered=int((slack < 0).sum()),
        min_transverse_slack_mm=float(slack.min()),
    )


if __name__ == "__main__":
    fem, out = map(Path, sys.argv[1:])
    cells = inputs()[0]["sampled_cells"]
    with (out / "sections.txt").open() as fp:
        model = read(fp)
    results = dict(
        profiles=coverage(cells, np.load(fem / "probes.npz")["xyz"].reshape(-1, 3)),
        rasters=[coverage(cells, raster(model, fem, i)[0]) for i in range(2)],
    )
    print(results)
    save(results, out / "coverage.json")
