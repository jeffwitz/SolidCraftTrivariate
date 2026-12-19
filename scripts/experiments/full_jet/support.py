"""Post-score only: locate the probes relative to the compact corrections."""

from pathlib import Path
import numpy as np
import check
from full_jet_field import Field
from readback import von_mises


def main():
    m = Field()
    root = Path(__file__).resolve().parents[3] / "docs/results/opening-bevel-fit"
    old = np.load(root / "stresses.npz")
    new = np.load("stresses.npz")
    xyz = old["xyz"]
    observed = set()
    points = xyz.reshape(-1, 3)
    sample = m.sampler(np.load("u14.npy"))

    def record(cell, t, material):
        observed.add(cell["index"])
        return sample(cell, t, material)

    sigma = check.probe_cells(
        {p["id"]: p for p in m.body["parents"]},
        m.cells,
        points,
        m.job["material"],
        record,
    )
    np.testing.assert_allclose(
        sigma, new["14"].reshape(-1, 3, 3), rtol=1e-12, atol=1e-12
    )
    print(
        "probe cells, compact correction cells, intersection",
        len(observed),
        len(m.extra),
        sorted(observed.intersection(m.extra)),
    )
    print("station ranges", points.min(0), points.max(0))
    for i, j in np.ndindex(2, 2):
        series = [von_mises(f[i, j]) for f in (old["P5"], old["q8"], new["14"])]
        print("at FEM peak", i, j, [s[series[0].argmax()] for s in series])
    sizes = np.bincount(m.labels)
    for g in np.flatnonzero(sizes == sizes.max()):
        p = np.vstack([m.cells[i]["field_xyz"] for i in np.flatnonzero(m.labels == g)])
        print(
            "largest polynomial groups: group, count, nodal range",
            g,
            sizes[g],
            p.min(0),
            p.max(0),
        )


if __name__ == "__main__":
    main()
