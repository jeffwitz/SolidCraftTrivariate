from pathlib import Path
import sys
from solve import run
from space import Mesh, build
from assess import assess

if __name__ == "__main__":
    folder = Path(sys.argv[1])
    name = sys.argv[2]
    m = Mesh(name)
    n, c = build(m, 4)
    print(name, len(n) * 3, sum(map(len, c)), flush=True)
    del n, c
    for q in (6, 9):
        run(m, 4, q, folder / "fields" / f"{name}-graded-4-{q}.npz")
    assess(folder, name, True)
