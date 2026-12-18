from collections import Counter
import sys
from pathlib import Path

if __name__ == "__main__":
    from field import read
from fan import evaluate
from determinant import zeros


def scan(pts, cells):
    z = {}
    for i, rs in cells.items():
        if len(rs) == 40:
            continue
        net = [evaluate(row, pts) for row in rs]
        if zero := zeros(net):
            z[i] = zero
    return z


if __name__ == "__main__":
    pts, cells, orders, right = read(Path(sys.argv[1]))
    z = scan(pts, cells)
    print(len(z), "singular cells")
    for s, k in Counter(tuple(q.items()) for q in z.values()).items():
        print(k, s)
