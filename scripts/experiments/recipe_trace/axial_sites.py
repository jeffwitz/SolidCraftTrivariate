"""Frozen stations in the physical sketch frame; no mesh projection."""

import sys
from pathlib import Path
import numpy as np
from src.exact.bernstein import derivative
from maps import bern
from floor_partition import Floor
from cross_archive import FIXTURE
from profiles import read


def stations(
    f,
    fractions=(0.173, 0.391, 0.643, 0.827),
    lips=(0.32, 0.86),
    inward=0.63,
    depths=(2.67, 3.31, 5.69, 6.27, 7.61, 7.89),
):
    turns = {
        tuple(sorted((tuple(c[0]), tuple(c[-1])))) for arcs in f.caps for c in arcs
    }
    fractions = np.asarray(fractions)
    rows = []
    names = []
    indices = []
    floor = float(f.levels[0])
    for i, (edge, c) in enumerate(f.outer.items()):
        tag = "end" if edge in turns else "band"
        q = bern(len(c) - 1)(fractions) @ c.astype(float)
        t = bern(len(c) - 2)(fractions) @ derivative(c).astype(float)
        n = t[:, ::-1] * [-1, 1] / np.linalg.norm(t, axis=1)[:, None]
        variants = []
        for d in lips:
            variants.extend([("plug", d, d), ("adjacent", -d, d), ("wall", -d, -d)])
        variants.extend([("layers", inward, s) for s in depths])
        for label, offset, layer in variants:
            x, z = (q + offset * n).T
            rows.append(np.column_stack([x, np.full(len(x), floor + layer), z]))
            names.extend([tag + "-" + label] * len(x))
            indices.extend((i, t, offset, layer) for t in fractions)
    if turns - set(f.outer) or len(f.outer) != 34:
        raise ValueError("incomplete footprint")
    return dict(xyz=np.vstack(rows), group=np.array(names), positions=np.array(indices))


if __name__ == "__main__":
    data = stations(Floor(read(FIXTURE), archive=True))
    print(np.unique(data["group"], return_counts=True))
    np.savez_compressed(Path(sys.argv[1]) / "sites.npz", **data)
