"""Match actual dimensions by mesh size alone before solving."""

import json
from pathlib import Path
import sys
import numpy as np
from skfem import Basis, ElementVector, ElementTetP2
from shaft_fem import mesh, solve
from shaft_compare import run


def select(target):
    guess = (20880 / target) ** (1 / 2.75)
    log = []
    for j in range(201):
        h = round(guess * (1 + (-1) ** j * ((j + 1) // 2) * 0.001), 7)
        t = mesh(h)
        b = Basis(t, ElementVector(ElementTetP2()), intorder=2)
        n = b.N - len(b.get_dofs(lambda x: np.isclose(x[2], 0)).all())
        log.append([h, int(n)])
        if abs(n / target - 1) <= 0.01:
            return t, log
    raise ValueError((target, log))


def match(root, name):
    target = json.loads((root / f"{name}.json").read_text())["free_dofs"]
    t, log = select(target)
    (root / f"{name}-search.json").write_text(json.dumps(log))
    solve(root, name, t)
    run(root, "fem-" + name)
    assert (
        log[-1][1] == json.loads((root / f"fem-{name}.json").read_text())["free_dofs"]
    )


if __name__ == "__main__":
    for name in sys.argv[2:]:
        match(Path(sys.argv[1]), name)
