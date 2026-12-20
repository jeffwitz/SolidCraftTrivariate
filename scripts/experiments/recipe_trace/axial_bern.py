import sys
from pathlib import Path
import numpy as np
from space import load, Space
from maps import array
from travel import select, target
from imposed import adapted, equilibrate, prescribed
from elastic import assemble
import json


def run(folder):
    m = load()
    patch = tuple(select(m, False))
    s = Space(adapted(m, patch), np.zeros(len(m.nets), int))
    k, rhs, geo = assemble(s, 6)
    for name in "PU":
        lift, mask = prescribed(s, patch, {2: target()["d"]})
        if name == "P":
            mask[:] = False
            lift[:] = 0
        u, res = equilibrate(k, s, rhs if name == "P" else 0 * rhs, lift, mask)
        ids = np.stack([a for a, _ in s.maps])
        p = np.indices((3, 3, 3)).reshape(3, -1).T / 2
        nodal = array((2, 2, 2), p)[0] @ u[ids]
        np.save(folder / f"bern-{name}.npy", nodal)
        (folder / f"bern-{name}.json").write_text(
            json.dumps({**geo, **res}, indent=2) + "\n"
        )
        print(name, res, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
