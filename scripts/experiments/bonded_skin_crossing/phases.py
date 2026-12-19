"""Integrate K = K_strong(full solid) + (K_weak - K_strong)(core)."""

from dataclasses import replace
import json
import sys
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from bulk import system
from material_intervals import axes, require
from skin import design, WIDTH, NU, CORE, SKIN


def phases(q):
    d, b, s = design()
    a = list(axes(d))
    core = replace(d, bore=b, side=s, depth=d.depth + WIDTH, bevel=0.0)
    K, f, v = system(d, a, dict(young_mpa=SKIN, poisson=NU), q)
    C, _, w = system(core, a, dict(young_mpa=SKIN - CORE, poisson=NU), q)
    info = dict(
        volume=v["volume"],
        area=v["area"],
        core=w["volume"],
        skin=v["volume"] - w["volume"],
    )
    require(0 < info["skin"] < v["volume"], "phase volume")
    B = K - C
    require(np.min(B.diagonal()) >= -1e-8, "negative diagonal")
    print(info, flush=True)
    Path(f"sizes{q}.json").write_text(json.dumps(info, indent=2) + "\n")
    sp.save_npz(f"bulk{q}", B, compressed=False)
    np.save(f"top{q}", f)


if __name__ == "__main__":
    for q in map(int, sys.argv[1:]):
        phases(q)
