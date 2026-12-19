"""Hermite transmission of each transverse THB through its native axial join."""

from collections import defaultdict
import numpy as np
from scipy import sparse
from wall_space import records, hierarchy, leaves, section
from domain import surfaces, af
from solve import rule


def lifted(t, J, values, end):
    # r=0 on the shared plane, r=1 at the far end of this layer.
    sign = 1 - 2 * end
    r = sign * (t[:, 2] - end)
    a = (1 - r) ** 2
    dy = sign * r * J[:, 1, 2]
    h = np.stack([a * (1 + 2 * r), a * dy], axis=1)
    inv = np.linalg.inv(J)
    dr = sign * inv[:, 2]
    dh = np.stack(
        [(-6 * r * (1 - r))[:, None] * dr, (-2 * dy * (1 - r))[:, None] * dr], axis=1
    )
    dh[:, 1, 1] += a
    # Product rule including the variation of the thickness. At r=0
    # the slope lift has exactly the physical axial unit derivative.
    v = values[:, 0, :]
    grad = values[:, 1:, :].transpose(0, 2, 1) @ inv[:, :2]
    du = (
        grad[:, :, None, :] * h[:, None, :, None]
        + v[:, :, None, None] * dh[:, None, :, :]
    )
    return (v[:, :, None] * h[:, None, :]).reshape(len(t), -1), du.reshape(
        len(t), -1, 3
    )


class Walls:
    def __init__(self, field):
        doc = records()
        n = doc["n"]
        self.finest = n * 4
        self.active = defaultdict(list)
        self.parts = {}
        ops = [[sparse.eye(field.n, format="csr")] for _ in range(2)]
        self.n = field.n
        for i, j, side, marks in doc["pairs"]:
            masks, spaces, steps = hierarchy(n, side, marks, 2)
            T = spaces[-1][1]
            for k, op in enumerate(steps):
                ops[k].append(sparse.kron(op, sparse.eye(2), format="csr"))
            for cell, end in ((i, 1), (j, 0)):
                if cell in self.parts and self.parts[cell][0] != (side, marks):
                    raise ValueError("inconsistent section")
                self.parts[cell] = (
                    (side, marks),
                    T,
                    np.array([(n * 2**level, a, b) for level, a, b in leaves(masks)]),
                )
                self.active[cell].append((end, self.n))
            self.n += 2 * T.shape[1]
        lower, upper = [sparse.block_diag(a, format="csr") for a in ops]
        self.trans = [
            sparse.eye(self.n, format="csr")[:, : field.n],
            upper @ lower,
            upper,
            sparse.eye(self.n, format="csr"),
        ]
        self.trans = [sparse.kron(p, sparse.eye(3), format="csr") for p in self.trans]
        for faces in surfaces(field.body, field.cells, field.job):
            for i, k, s in faces:
                if i in self.active and (k != 1 or s == self.parts[i][0][0]):
                    raise ValueError("nonzero boundary lift")

    def evaluate(self, i, t, J, unique=None):
        T = self.parts[i][1]
        cols, A = section(T, self.finest, t[:, :2] if unique is None else unique)
        if unique is not None:
            A = A.repeat(len(t) // len(unique), axis=0)
        ids = []
        values = []
        grad = []
        for end, start in self.active[i]:
            v, g = lifted(t, J, A, end)
            ids.append(start + (2 * cols[:, None] + np.arange(2)).ravel())
            values.append(v)
            grad.append(g)
        return (
            np.concatenate(ids),
            np.concatenate(values, axis=1),
            np.concatenate(grad, axis=1),
        )

    def panels(self, q):
        uv, w = rule(q, 2)
        z, dz = rule(q, 1)
        for i, (_, _, leaves_) in self.parts.items():
            for a in range(0, len(leaves_), 12):
                cells = leaves_[a : a + 12]
                size = 1 / cells[:, 0]
                xy = ((cells[:, None, 1:] + uv) * size[:, None, None]).reshape(-1, 2)
                t = np.column_stack([xy.repeat(q, axis=0), np.tile(z[:, 0], len(xy))])
                weights = np.einsum("i,j,k->ijk", size**2, w, dz).ravel()

                def extra(jac, cell=i, pts=t, unique=xy):
                    ids, _, g = self.evaluate(cell, pts, jac, unique)
                    return ids, g

                yield i, (t, weights, extra)

    def check_jets(self, field):
        # Compare actual paired displacement and gradient functions using
        # both physical maps. Other incident lifts must vanish on that plane.
        pts, _ = rule(4, 2)
        worst = 0.0
        for i, j, side, marks in records()["pairs"]:
            rows = []
            for a, end in ((i, 1), (j, 0)):
                t = np.column_stack([pts, np.full(len(pts), end)])
                _, _, J = af.basis(field.cells[a], t)
                ids, v, g = self.evaluate(a, t, J)
                rows.append(
                    {k: np.column_stack([v[:, r], g[:, r]]) for r, k in enumerate(ids)}
                )
            p, b = rows
            worst = max(
                worst,
                max(
                    np.max(abs(p.get(k, 0) - b.get(k, 0))) for k in p.keys() | b.keys()
                ),
            )
        if worst > 1e-7:
            raise ValueError(("join jet", worst))
        print("max sampled lift defect", worst, flush=True)
