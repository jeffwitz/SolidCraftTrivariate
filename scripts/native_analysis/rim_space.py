"""Conforming rational volume field on certified terminal-span replacements."""

from collections import defaultdict
from fractions import Fraction
import json

import numpy as np

from .recipe_space import OutsideRecipe, basis, elevated_net, lame

BASIS = "recipe_rational_volume_c0"


def exterior(body):
    """Expand native physical regions, not plane tests on the new points."""
    tags = {}
    parents = {p["id"]: p for p in body["parents"]}
    for face in body["boundary_regions"]:
        side = face["region"]
        name, axis, high = side["parent"], side["axis"], side["upper"]
        z = sorted(set(Fraction(*k) for k in parents[name]["knots"][2]))
        if axis == 2:
            spans = [len(z) - 2 if high else 0]
        else:
            a, b = (z.index(Fraction(*k)) for k in side["domain"][1])
            spans = range(a, b)
        for j in spans:
            key = name, j, axis, int(high)
            if key in tags:
                raise ValueError("duplicate exterior region")
            tags[key] = face["feature"]
    return tags


def aligned(f, g):
    # Canonical D4 order from corners; require the FULL homogeneous trace.
    candidates = (
        (a, b)
        for u, v in [(f, g), (f.swapaxes(0, 1), g.T)]
        for i, j in [(1, 1), (-1, 1), (1, -1), (-1, -1)]
        for a, b in [(u[::i, ::j], v[::i, ::j])]
    )
    a, b = min(
        candidates, key=lambda pair: tuple(pair[0][:: len(f) - 1, :: len(f) - 1].flat)
    )
    return tuple(a.flat), b


class Volume:
    smooth = 0

    def __init__(self, rows, raw):
        self.rows = rows
        self.p = p = max(3, max(max(r["degree"]) for r in rows))
        n = p + 1
        if p > 5 or len(rows) * n**6 > 4000000:
            raise OutsideRecipe("volumetric field storage budget")
        self.degree = [p] * 3
        self.ids = np.arange(len(rows) * n**3).reshape(-1, n, n, n)
        rep = np.arange(self.ids.size)

        def root(i):
            while i != rep[i]:
                rep[i] = rep[rep[i]]
                i = rep[i]
            return i

        self.nets = []
        self.tags = []
        tags = exterior(json.loads(raw)["body"])
        pairs = defaultdict(list)
        for r, grid in zip(rows, self.ids, strict=True):
            raw_net = np.array(r["controls"], object).reshape(
                *(d + 1 for d in r["degree"]), 4
            )
            net = elevated_net(raw_net, p)
            self.nets.append(net.reshape(-1, 4).astype(float))
            self.tags.append({})
            for axis, side in np.ndindex(3, 2):
                tag = tags.pop((r["native_parent_id"], r["span"], axis, side), None)
                if tag is not None:
                    self.tags[-1][axis, side] = tag
                    continue
                key, g = aligned(np.take(net, -side, axis), np.take(grid, -side, axis))
                pairs[key].append(g)
        if tags or any(len(a) != 2 for a in pairs.values()):
            raise ValueError("incomplete or nonconforming native face trace")
        for a, b in pairs.values():
            for i, j in zip(a.flat, b.flat, strict=True):
                rep[root(i)] = root(j)
        unique, ids = np.unique([root(i) for i in range(len(rep))], return_inverse=True)
        self.ids = ids.reshape(self.ids.shape)
        self.rough = len(pairs)
        self.size = len(unique)
        self.fixed = np.zeros((self.size, 3), bool)
        for grid, faces in zip(self.ids, self.tags, strict=True):
            for (axis, side), tag in faces.items():
                if tag == "start":
                    self.fixed[np.take(grid, -side, axis)] = True

    def response(self, i, u, pts, mat):
        x, v, g, _ = physical(self.nets[i], tensor(self.p, pts))
        a = u[self.ids[i].ravel()]
        grad = a.T @ g
        eps = (grad + grad.swapaxes(1, 2)) / 2
        lam, mu = lame(mat)
        sig = 2 * mu * eps + lam * np.trace(eps, axis1=1, axis2=2)[
            :, None, None
        ] * np.eye(3)
        return x, v @ a, eps, sig


def tensor(p, pts):
    lines = [basis(p, x) for x in pts.T]
    return np.stack(
        [
            np.einsum(
                "pi,pj,pk->pijk", *(b[k == a] for k, b in enumerate(lines))
            ).reshape(len(pts), -1)
            for a in (-1, 0, 1, 2)
        ]
    )


def physical(net, t):
    h = t @ net
    w = h[0, :, 3:]
    x = h[0, :, :3] / w
    j = ((h[1:, :, :3] - x * h[1:, :, 3:]) / w).transpose(1, 2, 0)
    if not np.all(np.linalg.det(j) > 0):
        raise ArithmeticError("floating volume Jacobian")
    v = t[0] * net[:, 3] / w
    d = ((t[1:] * net[:, 3] - v * h[1:, :, 3:]) / w).transpose(1, 2, 0)
    return x, v, d @ np.linalg.inv(j), j


def integrate(space, mat, x, w, traction):
    lam, mu = lame(mat)
    q = len(x)
    xyz = np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
    weights = np.einsum("i,j,k->ijk", w, w, w).ravel()
    v = tensor(space.p, xyz)
    top = np.column_stack([xyz[: q * q, 1:], np.ones(q * q)])
    land = tensor(space.p, top)
    for h, tags in zip(space.nets, space.tags, strict=True):
        _, _, g, j = physical(h, v)
        dv = np.linalg.det(j) * weights
        z = g.reshape(len(dv), -1) * np.sqrt(dv[:, None])
        n = len(h)
        a = (z.T @ z).reshape(n, 3, n, 3).transpose(0, 2, 1, 3)
        k = lam * a + mu * (
            a.swapaxes(-1, -2)
            + np.trace(a, axis1=-2, axis2=-1)[:, :, None, None] * np.eye(3)
        )
        rhs = np.zeros((n, 3))
        area = 0.0
        for face, tag in tags.items():
            if tag != "end":
                continue
            if face != (2, 1):
                raise ValueError("unexpected cap side")
            xy, b, _, j = physical(h, land)
            da = (
                np.linalg.norm(np.cross(j[:, :, 0], j[:, :, 1]), axis=1)
                * np.outer(w, w).ravel()
            )
            area += da.sum()
            rhs += b.T @ (da[:, None] * traction(xy))
        yield k, dv.sum(), area, rhs
