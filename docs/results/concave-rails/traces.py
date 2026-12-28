"""Audit assembled Q2 boundaries against exact parent traces and incidence."""

import json
from itertools import product
from mesh import spans
from recipe import build
from loaded import LEVELS
import numpy as np
from fractions import Fraction as F


def check_parents(case):
    nets = {}
    for pid, ix, H in spans(json.load(open(case + ".body.json"))):
        if case == "pocket" and pid[1] != "0":
            continue
        i = int(pid[1]) if case == "step" else ix[0] // 2
        j = {"L": 0, "H": 2, "C": 3}[pid[0]] + ix[1] // 2
        nets[i, j, ix[2]] = H

    def equal(a, b):
        assert a.shape == b.shape
        assert np.all(a * b.flat[3] == b * a.flat[3])

    for i in range(2):
        for k in range(2):
            equal(nets[i, 1, k][:, -1], nets[i, 2, k][:, 0])
            if case == "pocket":
                centre = nets[0, 3, k]
                equal(
                    nets[i, 0, k][:, 0], centre[:, -1] if i == 0 else centre[-1, ::-1]
                )
    for j in range(3):
        for k in range(2 + (j == 2)):
            equal(nets[0, j, k][-1], nets[1, j, k][0])
    # Check the whole transverse rational profile at each longitudinal
    # control, including the oblique wall. Clearing the denominator,
    # the map is an affine image of the meridian used by contact().
    for i in range(2):
        for H in nets[i, 1, 1]:
            G = H[::-1, ::-1]
            X = G[..., :3] / F(int(G[0, 0, 3]))
            W = G[..., 3] / F(int(G[0, 0, 3]))
            assert W.tolist() == [[1, 1], [1, 1], [2, 2]]
            assert X[:, :, 2].tolist() == [[7, 3], [5, 3], [10, 6]]
            A = X[0, 0]
            B = (X[2, 0] - 2 * A) / 4
            for a, b in product(range(3), range(2)):
                assert all(
                    X[a, b, :2]
                    == W[a, b] * A[:2] + [[0, 0], [0, 1], [4, 4]][a][b] * B[:2]
                )
            if case == "step":
                assert B[0] == 1
                if A[1] == 5:
                    assert B[1] == F(7, 20)
    return len(nets)


def check_mesh(case, local):
    n, a = LEVELS[local]
    parts, _, _ = build(case, n, 0, a, True, local, True)
    faces = {}
    pairs = 0
    boundaries = 0
    for h, ids, _, _, _, (i, j, k, u, v, w) in parts:
        for axis, side in product(range(3), range(2)):
            sel = np.take(np.arange(27).reshape(3, 3, 3), 2 * side, axis=axis).ravel()
            order = sel[ids[sel].argsort()]
            label = tuple(ids[order])
            gauge = h[order, 3] / h[order[0], 3]
            # A cut internal to a span always has a neighbour.
            outer = False
            if (u, v, w)[axis][side] == side:
                if axis == 0:
                    outer = i == side if j != 3 else not side
                elif axis == 1:
                    outer = (
                        (j == 0 and not side and case == "step")
                        or (j == 2 and (side or k == 2))
                        or (j == 3 and not side)
                    )
                else:
                    outer = k == (2 if j == 2 else 1) if side else k == 0
            if outer:
                boundaries += 1
            elif label in faces:
                assert max(abs(faces.pop(label) - gauge)) < 1e-10
                pairs += 1
            else:
                faces[label] = gauge
    assert not faces and 2 * pairs + boundaries == 6 * len(parts), len(faces)
    print(
        case, local, "interfaces", pairs, "exterior or symmetry", boundaries, flush=True
    )


if __name__ == "__main__":
    for case in ("step", "pocket"):
        print(case, "validated spans in solve", check_parents(case))
        for k in LEVELS:
            check_mesh(case, k)
