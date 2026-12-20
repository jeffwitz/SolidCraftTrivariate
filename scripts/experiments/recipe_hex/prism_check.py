"""Offline C0 patch and elasticity checks on a transient prism insert.

Use a freshly compiled U1 body. Nothing in this module creates a document,
changes the driver or treats an output field as an editable mixed body.
"""

from collections import defaultdict
from math import comb
import os
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from native_analysis import rim_space as vol
from native_analysis.recipe_space import elevated_net, basis, lame
from native_analysis.recipe_elastic import rule
from src.exact.bernstein import elevate


def indices(n):
    return [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]


def prism_basis(n, points):
    u, v, t = points.T

    def bern(d):
        return {
            (i, j): comb(d, i)
            * comb(d - i, j)
            * u**i
            * v**j
            * (1 - u - v) ** (d - i - j)
            for i, j in indices(d)
        }

    low, high = bern(n - 1), bern(n)
    zero = np.zeros_like(u)
    f = np.stack(list(high.values()), axis=1)
    du, dv = [
        n
        * np.stack(
            [low.get((i - di, j - dj), zero) - low.get((i, j), zero) for i, j in high],
            axis=1,
        )
        for di, dj in [(1, 0), (0, 1)]
    ]
    g, dg = basis(n, t)
    return np.stack(
        [
            (a[:, :, None] * b[:, None, :]).reshape(len(u), -1)
            for a, b in [(f, g), (du, g), (dv, g), (f, dg)]
        ]
    )


def charts(body, sectors, p):
    # The only exterior sides of a terminal opening span are wall and land.
    tags = vol.exterior(body)
    for parent in body["parents"]:
        name = parent["id"]
        net = np.array(parent["controls"], object).reshape(*parent["shape"], 4)
        n = parent["degrees"][2]
        for k in range(0, net.shape[2] - 1, n):
            flags = {a[2:]: tags.pop(a) for a in list(tags) if a[:2] == (name, k // n)}
            if name in sectors and k + n == net.shape[2] - 1:
                if set(flags) != {(0, 0), (2, 1)} or flags[2, 1] != "end":
                    raise ValueError("unexpected rim exterior")
                sector = sectors[name]
                yield elevated_net(sector.lower, p), {(0, 0): flags[0, 0]}
                yield elevated_net(sector.outer, p), {(2, 1): flags[2, 1]}
            else:
                yield elevated_net(net[:, :, k : k + n + 1], p), flags
    if tags:
        raise ValueError("stale exterior")
    for s in sectors.values():
        yield np.stack([elevate(s.wedge[i], p) for i in indices(p)]), None


def connections(h, grid, flags, p):
    if flags is not None:
        for axis, side in np.ndindex(3, 2):
            if (axis, side) not in flags:
                yield vol.aligned(np.take(h, -side, axis), np.take(grid, -side, axis))
    else:
        # The hypotenuse times the angular interval is the free treatment.
        for axis in (0, 1):
            k = [i for i, pair in enumerate(indices(p)) if not pair[axis]]
            yield vol.aligned(h[k], grid[k])
        # Same meridian coordinates at both ends; no inferred permutation.
        for j in [0, -1]:
            yield tuple(h[:, j].flat), grid[:, j]


class Mixed:
    def __init__(self, body, sectors):
        self.p = p = max(3, max(max(k["degrees"]) for k in body["parents"]))
        self.nets = []
        self.flags = []
        pairs = defaultdict(list)
        raw = []
        total = 0
        for h, flags in charts(body, sectors, p):
            h = h / h.reshape(-1, 4)[0, 3]
            self.nets.append(h.reshape(-1, 4).astype(float))
            self.flags.append(flags)
            grid = np.arange(total, total + h.size // 4).reshape(h.shape[:-1])
            total += grid.size
            raw.append(grid)
            for key, ids in connections(h, grid, flags, p):
                pairs[key].append(ids)
        if any(len(side) != 2 for side in pairs.values()):
            raise ValueError("unpaired mixed face")
        self.interfaces = len(pairs)
        self.hexes = len(raw) - len(sectors)
        # Full homogeneous traces have now matched. Identify the corresponding
        # scalar Bernstein indices by connected components, never xyz snapping.
        edges = np.concatenate(
            [np.stack([i.ravel(), j.ravel()], axis=0) for i, j in pairs.values()],
            axis=1,
        )
        graph = sparse.coo_matrix(
            (np.ones(edges.shape[1]), tuple(edges)), shape=(total, total)
        )
        self.size, ids = sparse.csgraph.connected_components(graph, directed=False)
        self.ids = [ids[row] for row in raw]
        self.fixed = np.zeros(self.size, bool)
        for grid, flags in zip(self.ids, self.flags, strict=True):
            for (axis, side), tag in (flags or {}).items():
                if tag == "start":
                    self.fixed[np.take(grid, -side, axis)] = True

    def evaluate(self, i, x):
        f = vol.tensor if i < self.hexes else prism_basis
        return vol.physical(self.nets[i], f(self.p, x))

    def integrals(self, mat, q):
        x, w = rule(q)
        h = SimpleNamespace(
            nets=self.nets[: self.hexes], tags=self.flags[: self.hexes], p=self.p
        )
        yield from vol.integrate(h, mat, x, w, lambda xy: np.array([0.0, 0.0, -1.0]))
        # Duffy only changes the quadrature. Derivatives are on the true prism.
        u, v, t = np.stack(np.meshgrid(x, x, x, indexing="ij")).reshape(3, -1)
        dw = np.einsum("i,j,k->ijk", w, w, w).ravel() * (1 - v)
        tab = prism_basis(self.p, np.column_stack([u * (1 - v), v, t]))
        lam, mu = lame(mat)
        for h in self.nets[self.hexes :]:
            _, _, g, j = vol.physical(h, tab)
            dv = dw * np.linalg.det(j)
            b = np.einsum("qai,qbj,q->abij", g, g, dv, optimize=True)
            ke = lam * b + mu * (
                b.swapaxes(-1, -2)
                + np.trace(b, axis1=-2, axis2=-1)[:, :, None, None] * np.eye(3)
            )
            yield ke, dv.sum(), 0.0, np.zeros((len(h), 3))


def solve(space, mat, q):
    # Assemble different block sizes with one sparse scalar index per mode.
    def keys(g):
        i = g.ravel().astype(np.int64)
        return (i[:, None] * space.size + i).ravel()

    pattern = np.unique(np.concatenate([keys(g) for g in space.ids]))
    blocks = np.zeros((len(pattern), 3, 3))
    rhs = np.zeros((space.size, 3))
    volume = area = 0.0
    for g, (k, dv, da, b) in zip(space.ids, space.integrals(mat, q), strict=True):
        blocks[np.searchsorted(pattern, keys(g))] += k.reshape(-1, 3, 3)
        rhs[g.ravel()] += b
        volume += dv
        area += da
    row, col = np.divmod(pattern, space.size)
    K = sparse.bsr_matrix(
        (blocks, col, np.r_[0, np.bincount(row).cumsum()]), shape=(rhs.size, rhs.size)
    ).tocsr()
    free = np.repeat(~space.fixed, 3)
    u = np.zeros(rhs.size)
    f = rhs.ravel()
    a = K[free, :][:, free].tocsr()
    if os.getenv("SCT_THB_DIRECT") == "mkl":
        from experiments.sparse_spd import Cholesky

        direct = Cholesky()
        try:
            direct.factorize(sparse.triu(a, format="csr"))
            u[free] = direct.solve(f[free])
        finally:
            direct.close()
    else:
        u[free] = sparse.linalg.spsolve(a, f[free], permc_spec="MMD_AT_PLUS_A")
    internal = K @ u
    defect = internal - f
    return dict(
        hexes=space.hexes,
        prisms=len(space.ids) - space.hexes,
        free_dofs=int(free.sum()),
        volume_mm3=volume,
        loaded_area_mm2=area,
        applied_force_n=rhs.sum(axis=0).tolist(),
        reaction_force_n=defect.reshape(-1, 3)[space.fixed].sum(axis=0).tolist(),
        c1_faces=0,
        c0_only_faces=space.interfaces,
        relative_residual=np.linalg.norm(defect[free]) / np.linalg.norm(f[free]),
        strain_energy_n_mm=u @ internal / 2,
        external_work_n_mm=u @ f,
    )
