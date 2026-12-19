"""Elasticity with a scalar MLS space times signed distance to the base."""

import ctypes as ct
import json
from pathlib import Path
import time
import numpy as np
from scipy import sparse as sp
from sites import cKDTree, pitch, inputs
from sparse_spd import Session


def ptr(a):
    if not a.flags.c_contiguous or a.dtype not in (np.int32, np.float64):
        raise ValueError("bad native array layout")
    return ct.c_void_p(a.ctypes.data)


class Field:
    def __init__(self, f, r=3.0):
        self.lib = ct.CDLL("./shape.so")
        self.lib.basis_rows.restype = ct.c_int
        self.lib.add.restype = None
        self.f = f
        self.s = np.ascontiguousarray(f["x"], dtype=float)
        self.n = len(self.s)
        self.tree = cKDTree(self.s)
        self.radius = r
        self.span = r * f["h"]

    def block(self, p):
        h, d = pitch(p, self.f)
        x = np.column_stack((p, np.full(len(p), self.f["h"]), h, d))
        lists = self.tree.query_ball_point(p, self.span)
        counts = np.fromiter(map(len, lists), np.int32)
        row = np.repeat(np.arange(len(p), dtype=np.int32), counts)
        ids = np.concatenate(lists).astype(np.int32)
        dr = self.s[ids] - p[row]
        ok = (dr[:, 0] / self.f["h"]) ** 2 + (dr[:, 1:] ** 2).sum(1) / h[
            row
        ] ** 2 < self.radius**2
        row, ids = row[ok], ids[ok]
        starts = np.r_[0, np.cumsum(np.bincount(row, minlength=len(p)))].astype(
            np.int32
        )
        g = np.zeros((len(ids), 4))
        fail = self.lib.basis_rows(
            len(p),
            ptr(self.s),
            ptr(starts),
            ptr(ids),
            ptr(x),
            ct.c_double(self.radius),
            ptr(g),
        )
        if fail:
            raise ValueError(f"{fail} moment failures")
        return row, ids, starts, g

    def assemble(self, points):
        pairs = self.tree.query_pairs(
            2 * self.span * (1 + 1e-12), output_type="ndarray"
        )
        n = self.n
        graph = sp.csr_matrix((np.ones(len(pairs)), pairs.T), shape=(n, n)) + sp.eye(n)
        graph.sort_indices()
        blocks = np.zeros((graph.nnz, 3, 3))
        for start in range(0, len(points), 4096):
            part = points[start : start + 4096]
            row, ids, starts, g = self.block(part[:, :3])
            t = sp.csr_matrix(
                (np.arange(len(ids), dtype=np.int32), ids, starts), shape=(len(part), n)
            ).tocsc()
            w = part[:, 3].copy()
            self.lib.add(
                n,
                len(part),
                *map(
                    ptr,
                    (
                        starts,
                        ids,
                        g,
                        w,
                        t.indptr,
                        t.indices,
                        t.data,
                        graph.indptr,
                        graph.indices,
                        blocks,
                    ),
                ),
            )
            if start % (4096 * 32) == 0:
                print(start, len(points), time.monotonic(), flush=True)
        return graph, blocks

    def load(self, points):
        load = np.zeros(self.n)
        for start in range(0, len(points), 4096):
            part = points[start : start + 4096]
            row, ids, _, g = self.block(part[:, :3])
            load += np.bincount(ids, weights=g[:, 0] * part[row, 3], minlength=self.n)
        return load


def elastic(graph, m, mat):
    mu = mat["young_mpa"] / (2 * (1 + mat["poisson"]))
    lam = 2 * mu * mat["poisson"] / (1 - 2 * mat["poisson"])
    v = lam * m + mu * m.transpose(0, 2, 1)
    v[:, range(3), range(3)] += mu * np.trace(m, axis1=1, axis2=2)[:, None]
    v[graph.indptr[:-1]] *= 0.5
    a = sp.bsr_matrix(
        (v, graph.indices, graph.indptr), shape=tuple(3 * i for i in graph.shape)
    ).tocsr()
    return a + a.T


def solve(field, q, job):
    load = np.load("load.npy")
    points = np.load(f"points{q}.npy")
    v = np.asarray(job["loads"][0]["vector_mpa"]) @ field.f["rot"]
    b = np.outer(field.load(load), v).ravel()
    k = elastic(*field.assemble(points), job["material"])
    print("assembled", len(b), k.nnz, flush=True)
    with Session() as solver:
        u = solver.solve(k, b)
    res = np.linalg.norm(k @ u - b) / np.linalg.norm(b)
    print(q, res, b @ u / 2, flush=True)
    # Reactions for prescribed constant translations: residual action on
    # the lift 1 - sum(N_free)/H, exactly one at z=0.
    area = load[:, 3].sum()
    f = v * area
    reaction = -f - (k @ u - b).reshape(-1, 3).sum(0) / field.s[:, 2].max()
    info = dict(
        relative_residual=res,
        applied_force_n=f.tolist(),
        reaction_force_n=reaction.tolist(),
        strain_energy_n_mm=b @ u / 2,
        volume_mm3=points[:, 3].sum(),
        area_mm2=area,
        free_dofs=len(u),
        samples=len(points),
    )
    Path(f"sol{q}.json").write_text(json.dumps(info, allow_nan=False))
    np.save(f"u{q}", u.reshape(-1, 3))


if __name__ == "__main__":
    _, j = inputs()
    field = Field(dict(np.load("sites.npz")))
    for q in (4, 6):
        solve(field, q, j)
