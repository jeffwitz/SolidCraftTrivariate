"""Remove a ring of three-quad round sectors. Build a common C0 trace space.

Only the original exterior round metadata, incidence and leg coordinates
identify a replaceable sector. Nothing here queries a load or reference field.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cached_property
from itertools import product
import numpy as np
from scipy import sparse
from maps import bern, affine_control
from space import face
from travel import setup, target
from imposed import prescribed
from rim_elements import affine_nodes


@dataclass
class Sector:
    old: tuple
    ends: np.ndarray  # oriented along sweep; rows of O, S and T corners
    xyz: np.ndarray  # (2,3,3) physical position of each corner
    panels: list  # retained hexa, face and meridian in its own orientation

    @cached_property
    def tapered(self):
        d = self.xyz[:, 1] - self.xyz[:, 0]
        return not np.array_equal(d[0], d[1])

    @cached_property
    def signs(self):
        a, b, c = self.xyz[0]
        return np.sign(np.linalg.det(np.stack([b - a, c - a, self.xyz[1, 0] - a])))


def sectors(s):
    m = s.mesh
    groups = defaultdict(list)
    outer = defaultdict(list)
    for e, key in enumerate(m.keys):
        if key[0] in ("rim-x", "rim-y"):
            groups[key[:-1]].append(e)
    removed = {e for group in groups.values() for e in group}
    for e, a, f, b, _ in m.pairs:
        if e in removed and f not in removed:
            outer[e].append((f, b))
        if f in removed and e not in removed:
            outer[f].append((e, a))
    if not groups:
        raise ValueError("no round sectors")
    for group in groups.values():
        if len(group) != 3 or s.levels[group].any():
            raise ValueError("requires three unrefined meridian quads")
        caps = []
        for k in (0, -1):
            row = Counter(int(v) for e in group for v in m.corners[e, :, :, k].flat)
            if sorted(row.values()) != [1, 1, 1, 2, 2, 2, 3]:
                raise ValueError("not a three-quad disk")
            tips = [v for v in row if row[v] == 1]
            on_arc = set(
                int(v)
                for e in group
                for side, tag in m.tags[e].items()
                if tag == "round"
                for v in face(m.corners[e], side).flat
            )
            (center,) = [v for v in tips if v not in on_arc]
            end, top = sorted(set(tips) - {center}, key=lambda v: m.x[v, 2])
            caps.append([center, end, top])
        ends = np.asarray(caps, int)
        corners = m.x[ends]
        panels = []
        for e in group:
            for f, side in outer[e]:
                if s.levels[f]:
                    raise ValueError("refined retained trace")
                vertices = face(m.corners[f], side)
                points = m.x[vertices]
                leg = 1 if (points[..., 2] == corners[0, 0, 2]).all() else 2
                a, b, c = corners[0, 0], corners[0, leg], corners[1, 0]
                first = b - a
                first -= ((first @ (c - a)) / ((c - a) @ (c - a))) * (c - a)
                radial = (points - a) @ first / (first @ first)
                t = np.array(
                    [
                        [int(v in set(m.corners[group, :, :, 1].flat)) for v in line]
                        for line in vertices
                    ]
                )
                if t.sum() != 2 or np.any((radial < 0) | (radial > 1)):
                    raise ValueError("invalid leg coordinates")
                panels.append((f, side, leg, radial, t))
        if len(panels) != 4:
            raise ValueError("not four retained subfaces")
        yield Sector(tuple(group), ends, corners, panels)


def trace_panel(leg, r, t):
    # The unique quadratic Bernstein coefficients under each affine interval
    # restriction: the middle row is the polar form at the two endpoints.
    a, b = r.min(), r.max()
    if a == b:
        raise ValueError("zero length leg")
    weights = np.stack(
        [bern(2)(a), [(1 - a) * (1 - b), a + b - 2 * a * b, a * b], bern(2)(b)]
    )
    ids = [0, 3, 1] if leg == 1 else [0, 4, 2]
    out = np.zeros((3, 3, 6, 3))
    for i, j in product(range(3), repeat=2):
        v = np.outer([2 - i, i], [2 - j, j]) / 4
        ii = round(2 * ((v * r).sum() - a) / (b - a))
        jj = round(2 * (v * t).sum())
        out[i, j, ids, jj] = weights[ii]
    return out.reshape(9, 18)


def retain_stencils(s, removed, used):
    """An interior junction of a removed quad must not remain a hidden DOF."""
    m = s.mesh
    changed = [
        i for i in range(len(m.x)) if used[i] and not used[m.stencil[i][0]].all()
    ]
    for i in changed:
        if i in m.fixed:
            raise ValueError("meridian meets clamp")
        m.neighbours[i] = {v for v in m.neighbours[i] if used[v]}
        m.stencil[i] = m._gradient(i)
    for e in removed:
        if {"top", "base"} & set(m.tags[e].values()):
            raise ValueError("loaded face would be removed")


class Mixed:
    def __init__(self):
        s, patch = setup(False)
        self.s, self.patch = s, patch
        self.sectors = list(sectors(s))
        self.removed = {e for sec in self.sectors for e in sec.old}
        used = np.zeros(s.n, dtype=bool)
        for e, (ids, _) in enumerate(s.maps):
            if e not in self.removed:
                used[ids] = True
        retain_stencils(s, self.removed, used)
        ids = {}
        stars = Counter()
        for i, sec in enumerate(self.sectors):
            stars.update(map(tuple, sec.ends))
            sec.ids = np.array(
                [
                    ids.setdefault(
                        (
                            ("station", tuple(sec.ends[k // 2]))
                            if k != 1
                            else ("cell", i),
                            j,
                        ),
                        len(ids),
                    )
                    for j in range(6)
                    for k in range(3)
                ],
                dtype=np.int32,
            )
        if set(stars.values()) != {2}:
            raise ValueError("end triangles do not pair")
        self.master = len(ids)
        self.matrix = self.constraint(used)
        self.n = self.matrix.shape[1]
        self.free = np.r_[np.ones(self.master, dtype=bool), s.free[self.independent]]
        self.nfree = 3 * int(self.free.sum())
        old, mask = prescribed(s, patch, {2: target()["d"]})
        self.lift = np.zeros((self.n, 3))
        self.mask = np.zeros_like(self.lift, dtype=bool)
        self.lift[self.master :] = old[self.independent]
        self.mask[self.master :] = mask[self.independent]
        for sec in self.sectors:
            ix = sec.ids.reshape(6, 3)[2]
            self.lift[ix, 2] = target()["d"]
            self.mask[ix, 2] = True
        np.testing.assert_array_equal((self.matrix @ self.lift)[mask], old[mask])
        assert self.mask.sum() == mask.sum() and self.free[self.mask[:, 2]].all()
        self.affine = np.zeros_like(self.lift)
        self.original_xyz = affine_control(s)
        self.affine[self.master :] = self.original_xyz[self.independent]

        self.gradients()
        np.testing.assert_allclose(
            (self.matrix @ self.affine)[self.used],
            self.original_xyz[self.used],
            rtol=0,
            atol=1.0e-10,
        )
        if not (self.matrix[self.used, :] @ np.ones(self.n) == 1).all():
            raise ValueError("lost constant")

    def constraint(self, used):
        s = self.s
        imposed = {}
        for sec in self.sectors:
            for e, side, leg, r, t in sec.panels:
                ix, trace = s.trace(e, side, 0)
                mat = trace.reshape(9, -1)
                if len(ix) != 9 or not np.array_equal(mat @ mat.T, np.eye(9)):
                    raise ValueError("non-permutation trace")
                for j, coeff in zip(ix, mat.T @ trace_panel(leg, r, t)):
                    row = {int(v): w for v, w in zip(sec.ids, coeff) if w}
                    if j in imposed and imposed[j] != row:
                        raise ValueError("conflicting leg restrictions")
                    imposed[j] = row
        independent = used.copy()
        independent[list(imposed)] = False
        self.independent = np.flatnonzero(independent)
        nn = self.master + len(self.independent)
        data = [(j, k, w) for j, d in imposed.items() for k, w in d.items()]
        data.extend((i, j, 1.0) for j, i in enumerate(self.independent, self.master))
        row, col, w = zip(*data)
        a = sparse.csr_matrix((w, (row, col)), shape=(s.n, nn))
        np.testing.assert_array_equal(a.sum(axis=1).A1, used)
        self.trace_columns = len(imposed)
        self.used = used
        return a

    def gradients(self):
        # The linear precision lift needs only the new six corner values and
        # neighboring stations. It vanishes identically on each hexa contact.
        neighbors = defaultdict(set)
        for sec in self.sectors:
            index = sec.ids.reshape(6, 3)
            corners = index[:3, ::2].T
            self.affine[sec.ids] = (
                sec.affine() if hasattr(sec, "chart") else affine_nodes(sec.xyz)
            )
            for i, j in product(range(2), range(3)):
                neighbors[corners[i, j]].update(
                    [
                        corners[1 - i, j],
                        corners[i, (j + 1) % 3],
                        corners[i, (j + 2) % 3],
                    ]
                )
        for sec in self.sectors:
            corners = sec.ids.reshape(6, 3)[:3, ::2].T.ravel()
            ids = sorted(set(sec.ids).union(*(neighbors[v] for v in corners)))
            sec.cols = np.asarray(ids, dtype=np.int32)
            sec.stencil = np.zeros((6, 3, len(ids)))
            for i, v in enumerate(corners):
                adj = sorted(neighbors[v])
                delta = self.affine[adj] - self.affine[v]
                h = np.linalg.norm(delta, axis=1)
                if np.linalg.matrix_rank(delta / h[:, None]) != 3:
                    raise ValueError("rank of prism vertex fit")
                j = np.linalg.pinv(delta / h[:, None]) / h
                sec.stencil[i][:, np.searchsorted(ids, adj)] = j
                sec.stencil[i, :, ids.index(v)] = -j.sum(axis=1)
