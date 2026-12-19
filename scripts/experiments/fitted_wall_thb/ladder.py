"""One common finest quadrature per order, then nested Galerkin solves."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from full_jet_field import Field
from solve import solve
from paired import Walls
from assemble_wall import assemble


NAMES = ("base", "seed", "one", "two")


def matrix(field, walls, q):
    info = dict(np.load(f"base{2 * q - 2}.npz"))
    k = sparse.load_npz(f"bulk{2 * q - 2}.npz")
    a, lift, volume = assemble(field, walls.panels(q), info["height"], walls.n)
    k.resize(a.shape)
    a = a + k
    lift[:, : 3 * field.n] += info["lift"]
    info["volume"] += volume
    rhs = np.zeros(a.shape[0])
    rhs[: 3 * field.n] = info["rhs"]
    print(q, a.shape, a.nnz, info["volume"], flush=True)
    return (a + a.T) * 0.5, rhs, lift, info


def run(field, walls, q):
    A, b, lift, info = matrix(field, walls, q)
    prev = None
    for name, p in zip(NAMES, walls.trans):
        K = A if name == "two" else (p.T @ (A @ p)).tocsr()
        f = p.T @ b
        u = solve(K, f)
        U = p @ u
        res = np.linalg.norm(p.T @ (A @ U - b)) / np.linalg.norm(f)
        energy = float(0.5 * U @ b)
        sol = dict(
            strain_energy_n_mm=energy,
            free_dofs=len(u),
            relative_residual=float(res),
            reaction_force_n=(lift @ U).tolist(),
            applied_force_n=info["force"].tolist(),
            area_mm2=float(info["area"]),
            volume_mm3=float(info["volume"]),
        )
        if prev is not None:
            delta = U - prev
            gain = energy - float(0.5 * prev @ b)
            work = float(0.5 * delta @ (A @ delta))
            sol.update(
                gain=gain,
                correction=work,
                identity_relative=abs(gain - work) / energy,
                identity_pass=bool(
                    min(gain, 0) >= -1.0e-7 * energy
                    and abs(gain - work) <= 1.0e-7 * energy
                ),
            )
        prev = U
        print(q, name, sol, flush=True)
        root = Path(name)
        root.mkdir(exist_ok=True)
        np.save(root / f"u{q}.npy", U.reshape(-1, 3))
        (root / f"q{q}.json").write_text(
            json.dumps(sol, allow_nan=False, indent=2) + "\n"
        )
        del K


if __name__ == "__main__":
    field = Field()
    walls = Walls(field)
    walls.check_jets(field)
    for q in map(int, sys.argv[1:]):
        run(field, walls, q)
