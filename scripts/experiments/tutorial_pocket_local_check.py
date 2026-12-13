"""One-sided stress samples on the same physical grid for consecutive FEM levels."""

import json
from pathlib import Path
import sys
import numpy as np
from tutorial_pocket_section import grid, fem


def sample(folder):
    y, z, p = grid()
    right = p[p[:, 1] > 4]
    # The scalar invariant is unchanged by either reflection.
    values = fem(folder, np.vstack((right, [4 + 1e-8, 5, 2.7])), indexed=True)
    half = values[:-1].reshape(len(y), -1)
    full = np.column_stack((half[:, ::-1], half))
    if (
        not np.isfinite(values[-1])
        or not np.isfinite(full[(z < 5.4) | (abs(y - 4) > 1.063)]).all()
    ):
        raise ValueError("Missing material sample")
    np.save(folder / "cut.npy", full)
    return full, values[-1]


def check(root, levels):
    y, z, _ = grid()
    zone = (abs(y - 4) <= 2) & (z >= 3.4)
    previous = None
    for level in levels:
        folder = root / level
        d = json.loads((folder / "metrics.json").read_text())
        a, d["probe_mpa"] = sample(folder)
        d["checks_ok"] = bool(
            d["residual"] < 1e-8
            and abs(1 + d["reaction"] / d["fz"]) < 1e-6
            and abs(d["volume"] / d["occ_volume"] - 1) < 0.001
            and abs(d["area"] / (64 - np.pi * 1.0625**2) - 1) < 0.001
        )
        if previous is not None:
            b, old = previous
            for key in ("energy", "mean_z", "probe_mpa"):
                d[key + "_change"] = abs(1 - old[key] / d[key])
            common = zone & np.isfinite(a) & np.isfinite(b)
            diff = abs(a[common] - b[common])
            d["samples"] = int(common.sum())
            d["relative_l2"] = np.linalg.norm(diff) / np.linalg.norm(a[common])
            d["p95_mpa"] = np.percentile(diff, 95)
            d["max_mpa"] = diff.max()
            d["stable"] = bool(
                d["checks_ok"]
                and d["energy_change"] < 0.001
                and d["mean_z_change"] < 0.001
                and d["probe_mpa_change"] < 0.01
                and d["relative_l2"] < 0.02
                and d["p95_mpa"] < 0.02
            )
        print(json.dumps(d), flush=True)
        previous = a, d


if __name__ == "__main__":
    check(Path(sys.argv[1]), sys.argv[2:])
