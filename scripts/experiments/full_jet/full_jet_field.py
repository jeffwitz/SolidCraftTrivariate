"""Per-cell physical Hermite evaluation of the fitted kernel."""

import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix

from domain import data, af, QQ
from ring_elastic import Patch
from jets import compact, hermite
from turn_elastic import polynomials


def shapes(box, xyz):
    factors = []
    for (a, b), x in zip(box, xyz.T):
        factors.append(
            [np.column_stack(hermite.__wrapped__(a, b, x, d)) for d in (0, 1)]
        )
    for d in range(-1, 3):
        yield np.einsum(
            "ni,nj,nk->nijk", *(f[int(d == k)] for k, f in enumerate(factors))
        ).reshape(len(xyz), 64)


class Field:
    def __init__(self):
        self.body, self.cells, self.job = data()
        p = Patch(self.body, self.cells, 16)
        pairs, base = json.loads(Path("planes.json").read_text())
        cols = compact(
            p, [(i, j, k, QQ(h)) for i, j, k, h in pairs], {i for i, k, h in base}
        )
        self.origin = p.origin.astype(float)
        self.inv = p.inverse.astype(float)
        self.extra = {}
        with np.load("space.npz") as datafile:
            self.labels = datafile["labels"]
            self.ends = datafile["ends"]
            n = int(datafile["n"])
            self.n = n + len(cols)
            trans = csr_matrix(
                (datafile["vv"], (datafile["rr"], datafile["cc"])),
                shape=(64 * len(self.ends), n),
            )
        self.maps = []
        for g in range(len(self.ends)):
            T = trans[64 * g : 64 * g + 64]
            ind = np.unique(T.indices)
            self.maps.append((ind, T[:, ind].toarray()))
        for i in set().union(*cols):
            active = [j for j, col in enumerate(cols) if i in col]
            self.extra[i] = (
                n + np.array(active),
                polynomials([cols[j][i] for j in active], float),
            )

    def eval(self, i, xyz):
        g = self.labels[i]
        ids, T = self.maps[g]
        v = np.stack([m @ T for m in shapes(self.ends[g], xyz)], axis=1)
        if i in self.extra:
            index, poly = self.extra[i]
            w = poly((xyz - self.origin) @ self.inv)
            w[:, 1:] = self.inv @ w[:, 1:]
            v = np.concatenate([v, w], axis=2)
            ids = np.r_[ids, index]
        return ids, v[:, 0], v[:, 1:].transpose(0, 2, 1)

    def sampler(self, U):
        def sample(c, t, mat):
            v, _, jac = af.basis(c, t)
            xyz = v @ c["field_xyz"]
            ids, a, G = self.eval(c["index"], xyz)
            du = U[ids].T @ G
            nu = mat["poisson"]
            s = (
                mat["young_mpa"]
                / (2 * (1 + nu))
                * (
                    du
                    + du.transpose(0, 2, 1)
                    + np.eye(3)
                    * np.trace(du, axis1=1, axis2=2)[:, None, None]
                    * (2 * nu / (1 - 2 * nu))
                )
            )
            return xyz, a @ U[ids], s, jac

        return sample
