"""Reuse each MLS evaluation and integrate all energy cross terms."""

import numpy as np
from atlas import load
from bubbles import sites
from material_solve import Field, elastic
from scipy import sparse as sp


class Coupled(Field):
    def block(self, p):
        row, ids, starts, g = super().block(p)
        if self.active:
            part = self.points[self.offset : self.offset + len(p)]
            if not np.array_equal(part[:, :3], p):
                raise ValueError("integration rows")
            self.offset += len(p)
            # Assemble one mixed gradient dyad per (bubble,site) pair.
            for k in np.unique(part[:, 4]).astype(int):
                if k < 0:
                    continue
                ix = np.flatnonzero(part[:, 4] == k)
                sl = slice(ix[0], ix[-1] + 1)
                lo, hi = starts[ix[0]], starts[ix[-1] + 1]
                grad = part[sl, 5:]
                wg = grad * part[sl, 3, None]
                self.diag[k] += grad.T @ wg
                self.cross.setdefault(k, {})
                unique, sub = np.unique(ids[lo:hi], return_inverse=True)
                u = starts[sl.start : sl.stop + 1] - lo
                z = np.stack(
                    [
                        sp.csr_matrix((v, sub, u), shape=(len(ix), len(unique))).T @ wg
                        for v in g[lo:hi, 1:].T
                    ],
                    axis=1,
                )
                dst = self.cross[k]
                for i, a in zip(unique, z):
                    dst[i] = dst.get(i, 0) + a
        return row, ids, starts, g

    def integrate(self, q, job):
        self.active = False
        v = np.asarray(job["loads"][0]["vector_mpa"]) @ self.f["rot"]
        b = np.outer(self.load(np.load("load.npy")), v).ravel()
        self.offset = 0
        self.active = True
        self.points = np.load(f"panels{q}.npy", mmap_mode="r")
        m = int(self.points[:, 4].max()) + 1
        self.diag = np.zeros((m, 3, 3))
        self.cross = {}
        graph, mm = self.assemble(self.points)
        if self.offset != len(self.points) or len(self.cross) != m:
            raise ValueError("missing rows")
        k = elastic(graph, mm, job["material"])
        sp.save_npz(f"global{q}", k, compressed=False)
        np.save(f"b{q}", b)
        keys = [(i, j) for j, d in self.cross.items() for i in d]
        np.savez(
            f"local{q}", diag=self.diag, ij=keys, ms=[self.cross[j][i] for i, j in keys]
        )
        print("assembled", q, k.shape, k.nnz, len(keys), flush=True)


if __name__ == "__main__":
    import sys

    for q in map(int, sys.argv[1:]):
        Coupled(sites()).integrate(q, load("job.json"))
