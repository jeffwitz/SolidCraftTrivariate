"""Reproduce the fixed independent face comparisons from SolidCraft STEP."""

from pathlib import Path
import numpy as np
from tet import generate, system, gm
import math, sys


def run(root, case, h, local=False):
    z = {"counterbored_plate": 5, "flange_6_holes": 28, "rounded_pocket_blind": 4}[case]
    seat = z == 5

    def size(dim, tag, x, y, t, current):
        d = abs(t - z)
        if seat:
            d = math.hypot(d, max(0, math.hypot(x - 10, y - 10) - 5))
        if local:
            assert seat
            return min(current, h, h / 8 + 0.28 * max(0, d - 0.75))
        return min(current, h, h / (4 if seat else 2) + 0.4 * d)

    p = root / "host" / (case + ".step")
    x, t, tri, lookup = generate(p, h, size)
    print(case, h, len(x), len(t), flush=True)
    if len(x) > 155000:
        gm.finalize()
        print("memory stop", flush=True)
        return
    u, info = system(x, t, tri, z, seat)
    print(case, h, info, flush=True)
    label = "local-" if local else ""
    np.savez_compressed(root / f"{label}{case}-{h}.npz", X=x, T=t, U=u, **info)
    gm.finalize()


if __name__ == "__main__":
    for case in sys.argv[2:]:
        for h in (4, 3, 2, 1.6, 1.4):
            run(Path(sys.argv[1]), case, h)
