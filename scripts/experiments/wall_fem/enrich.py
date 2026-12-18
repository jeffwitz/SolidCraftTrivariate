"""Project all three stiffness blocks to the active correction spaces."""

import numpy as np
import scipy.sparse as sp
from model import Model, OUT
from elasticity import solve
from thb import W, Y, patch, material


def moments(bs):
    return (bs.t[3:] - bs.t[:-3]) / 3


def active(side, q, L):
    p = patch(L)
    name = OUT / f"local{q}-{side}"
    v = np.kron(np.kron(moments(W), moments(W)), moments(Y))
    f = (p.T @ np.load(str(name) + "m.npy")) / (p.T @ v)
    assert f.min() > -1e-8
    return p[:, f >= 0.001]


def blocks(L, q):
    cross = []
    main = []
    for i in range(2):
        name = OUT / f"local{q}-{i}"
        p = active(i, q, L)
        print("tip", i, "level", L, "sites", p.shape[1], flush=True)
        V = sp.kron(p, sp.eye(3), format="csr")
        K = sp.load_npz(str(name) + "K.npz")
        C = sp.load_npz(str(name) + "C.npz")
        cross.append(material(C @ V))
        main.append(material(V.T @ K @ V))
    return sp.hstack(cross, format="csr"), sp.block_diag(main, format="csr")


if __name__ == "__main__":
    m = Model()
    for q, L in [(13, 3), (9, 3), (13, 0), (13, 1), (13, 2)]:
        solve(m, q, f"L{L}q", blocks(L, q))
