"""Add the matched local space to the archived native bulk. No FEM reads."""

import sys
import json
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
import numpy as np
import scipy.sparse as sp
from native_domain import setup
from wall_cut import cut_rule
from couple import plane
from bands import combine
from carriers import Cartesian
from material_intervals import require
from solve import upper_trace, run


def build(q):
    d, j, t, stage = setup()
    s, E, *_ = stage
    layout = (SimpleNamespace(c=range(E.shape[1])), s[1], SimpleNamespace(c=[0]))
    cross, inside, stats = [], [], []
    start = perf_counter()
    for clear in (False, True):
        b = Cartesian(d, clear)
        A, C = plane(b, s, E, q, lambda b, q: cut_rule(b, q, t))
        mass = C[:, :, 0, 0]
        scale = np.sqrt(np.diag(mass))
        ev = np.linalg.eigvalsh(mass / np.outer(scale, scale))
        require(ev.min() > 1e-10, "deficient section")
        info = dict(
            pitches=[a.pitch for a in b.halves],
            minimum=ev.min(),
            maximum=ev.max(),
            envelope=b.error,
            scalar=b.n,
        )
        print(q, clear, info, flush=True)
        stats.append(info)
        cross.append(combine(b, layout, A, j["material"], True))
        inside.append(combine(b, s, C, j["material"], False))
    B = sp.hstack(cross, format="csr")
    C = sp.block_diag(inside, format="csr")
    C = (C + C.T) * 0.5
    Path(f"coupling{q}.json").write_text(
        json.dumps(dict(bands=stats, seconds=perf_counter() - start), allow_nan=False)
    )
    sp.save_npz(f"B{q}", B, compressed=False)
    sp.save_npz(f"C{q}", C, compressed=False)


def solve(q):
    _, _, t, stage = setup()
    s, E, c, *_ = stage
    mask = np.load(f"top{q}.npy")
    require(np.array_equal(mask, upper_trace(t.physical, s, E)), "wrong platen")
    K, B, C = (sp.load_npz(f"{key}{q}.npz") for key in "KBC")
    base = np.repeat(c[:, 1] == s[2].t[0], len(s[1].c))
    top = np.zeros(K.shape[0], bool)
    top[2::3] = mask
    diag = K.diagonal().reshape(-1, 3).max(1)
    free = np.repeat((diag > diag.max() * 1e-11) & ~base, 3) & ~top
    require(free.sum() == 81467 and C.shape == (6840, 6840), "unmatched budget")
    system = sp.bmat([[K, B], [B.T, C]], format="csr")
    run(
        f"cartYq{q}",
        system,
        np.r_[free, np.ones(C.shape[0], bool)],
        np.r_[top, np.zeros(C.shape[0], bool)],
        base,
        K.shape[0],
    )


if __name__ == "__main__":
    {"build": build, "solve": solve}[sys.argv[1]](int(sys.argv[2]))
