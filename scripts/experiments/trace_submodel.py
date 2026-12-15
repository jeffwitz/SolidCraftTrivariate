"""Local brick elasticity check of a planar traction boundary."""

import json
from pathlib import Path
import numpy as np
from skfem import (
    MeshHex,
    Basis,
    ElementHex2,
    ElementVector,
    FacetBasis,
    LinearForm,
    asm,
)
from skfem.models.elasticity import linear_elasticity, lame_parameters
from scipy.sparse.linalg import splu
from trace_lift_check import sample
from trace_lift import evaluate as q2_evaluate


def evaluate(p, c, x, mat, *, stresses, point_cloud, trace=False):
    if "field_degrees" in c:
        from affine_space import evaluate_field

        return evaluate_field(c, x, mat, stresses=stresses, trace=trace)
    return q2_evaluate(
        p, c, x, mat, stresses=stresses, point_cloud=point_cloud, trace=trace
    )


class Box:
    def __init__(self, n, mat):
        if n < 1 or n % 2 == 0:
            raise ValueError("use odd positive element count")
        self.n = n
        r = np.linspace(-1, 1, n + 1)
        mesh = MeshHex.init_tensor(r, r, (r - 1) / 2)
        elem = ElementVector(ElementHex2())
        b = Basis(mesh, elem, intorder=5)
        self.lam, self.mu = lame_parameters(mat["young_mpa"], mat["poisson"])
        k = asm(linear_elasticity(self.lam, self.mu), b)
        self.ids = np.stack(b.split_indices(), 1)
        self.x = b.doflocs[:, self.ids[:, 0]].T
        x, y, z = self.x.T
        self.side = np.isclose(abs(x), 1) | np.isclose(abs(y), 1) | np.isclose(z, -1)
        self.d = self.ids[self.side].ravel()
        self.a = self.ids[~self.side].ravel()
        self.factor = splu(k[self.a][:, self.a].tocsc())
        self.c = k[self.a][:, self.d]
        top = mesh.facets_satisfying(lambda x: np.isclose(x[2], 0))
        fb = FacetBasis(mesh, elem, facets=top, intorder=5)

        def unit(i):
            return asm(LinearForm(lambda v, w: v[i]), fb)

        self.loads = np.stack([unit(i) for i in range(3)], axis=1)
        self.indices = np.rint((self.x + [1, 1, 1]) * [n, n, 2 * n]).astype(int)

    def solve(self, center, frame, radius, displacement, traction, depths):
        frame = np.asarray(frame, float)
        if not (
            radius > 0
            and np.isfinite(radius)
            and np.allclose(frame.T @ frame, np.eye(3))
        ):
            raise ValueError("invalid box")
        u = np.zeros(len(self.loads))
        points = center + radius * self.x[self.side] @ frame.T
        bc = np.asarray(displacement(points))
        if bc.shape != points.shape or not np.isfinite(bc).all():
            raise ValueError("invalid displacement")
        u[self.d] = (bc @ frame).ravel()
        rhs = radius * self.loads[self.a] @ (frame.T @ traction) - self.c @ u[self.d]
        u[self.a] = self.factor.solve(rhs)
        return [
            frame @ self.stress(u[self.ids], t / radius) @ frame.T / radius
            for t in depths
        ]

    def stress(self, u, depth):
        if not 0 <= depth <= 1:
            raise ValueError("depth outside box")
        n = self.n
        z = min(int(depth * n), n - 1)
        net = np.empty((2 * n + 1,) * 3 + (3,))
        net[tuple(self.indices.T)] = u
        block = net[n - 1 : n + 2, n - 1 : n + 2, 2 * (n - z - 1) : 2 * (n - z) + 1]
        t = 1 - depth * n + z
        l = np.array([(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)])
        dl = np.array([4 * t - 3, 4 - 8 * t, 4 * t - 1])
        g = n * np.stack(
            [
                (l @ (block[2, 1] - block[0, 1])) / 2,
                (l @ (block[1, 2] - block[1, 0])) / 2,
                dl @ block[1, 1],
            ],
            1,
        )
        return self.lam * np.trace(g) * np.eye(3) + self.mu * (g + g.T)


def vm(s):
    return float(np.sqrt(1.5) * np.linalg.norm(s - np.eye(3) * np.trace(s) / 3))


class Transfer:
    def __init__(self, folder, name, center, radius):
        from itertools import product

        def read(k):
            return json.loads((folder / (k + ".json")).read_bytes())

        sol = read(name)
        self.cells = sol["sampled_cells"]
        self.physical = None
        if sol.get("field_basis") == "experimental_physical_q2":
            from physical_grid import sampler
            self.physical = sampler(sol)
        self.plans = {int(i): v for i, v in sol.get("face_extensions", {}).items()}
        self.job = read("job")
        self.mat = self.job["material"]
        body = read("feature")["body"]
        self.parents = {p["id"]: p for p in body["parents"]}
        self.candidates = []
        grid = np.array(list(product(np.linspace(0, 1, 5), repeat=3)))
        for i, c in enumerate(self.cells):
            p = self.parents[c["native_parent_id"]]
            h = np.array(p["controls"], float)
            a = h[:, :3] / h[:, 3:]
            if np.any(
                (a.max(0) < center - 2 * radius) | (a.min(0) > center + 2 * radius)
            ):
                continue
            if self.physical:
                xyz = self.physical(c, grid, self.mat)[0]
            else:
                xyz = evaluate(p, c, grid, self.mat, point_cloud=True, stresses=False)[0]
            self.candidates.append((i, xyz.min(0), xyz.max(0)))

    def locate(self, points):
        remaining = np.ones(len(points), bool)
        for i, lo, hi in self.candidates:
            pad = (hi - lo) / 20 + 1e-10
            idx = np.where(
                remaining & np.all((points >= lo - pad) & (points <= hi + pad), 1)
            )[0]
            if not len(idx):
                continue
            c = self.cells[i]
            p = self.parents[c["native_parent_id"]]
            x = np.full((len(idx), 3), 0.5)
            for _ in range(16):
                if self.physical:
                    y, _, _, j = self.physical(c, x, self.mat)
                else:
                    y, _, _, j = evaluate(
                        p, c, x, self.mat, point_cloud=True, stresses=True, trace=True
                    )
                err = points[idx] - y
                ok = np.linalg.norm(err, axis=1) < 1e-11
                if ok.any():
                    remaining[idx[ok]] = False
                    yield i, idx[ok], x[ok]
                if ok.all():
                    break
                step = np.linalg.solve(j[~ok], err[~ok, :, None])[:, :, 0]
                z = np.clip(x[~ok] + step, 1e-13, 1 - 1e-13)
                move = np.any(z != x[~ok], 1)
                if not move.any():
                    break
                x = z[move]
                idx = idx[~ok][move]
            if not remaining.any():
                return
        raise ValueError(f"unlocated point {points[remaining][0]}")

    def __call__(self, points):
        u = np.zeros_like(points)
        for i, idx, x in self.locate(points):
            if self.physical:
                u[idx] = self.physical(self.cells[i], x, self.mat)[1]
                continue
            # Corrections vanish on every cell boundary.
            edge = np.any((x < 1e-11) | (x > 1 - 1e-11), 1)
            c = self.cells[i]
            if edge.any():
                u[idx[edge]] = evaluate(
                    self.parents[c["native_parent_id"]],
                    c,
                    x[edge],
                    self.mat,
                    point_cloud=True,
                    stresses=False,
                )[1]
            if not edge.all():
                u[idx[~edge]] = sample(
                    self.parents, self.cells, self.plans, i, x[~edge], self.mat
                )[1]
        return u


def probe(field, point):
    """Inspect an interior point and a uniaxial affine interpolation control."""
    from itertools import product

    i, _, x = next(field.locate(np.array([point])))

    def stress(cells):
        return sample(field.parents, cells, field.plans, i, x, field.mat)[2][0]

    actual = stress(field.cells)
    affine = field.cells.copy()
    grid = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
    nu = field.mat["poisson"]
    for j in [i] + [f[2] for f in field.plans.get(i, [])]:
        c = field.cells[j]
        if "field_degrees" in c:
            grid = np.array(
                list(product(*(np.linspace(0, 1, d + 1) for d in c["field_degrees"])))
            )
        xyz = evaluate(
            field.parents[c["native_parent_id"]],
            c,
            grid,
            field.mat,
            point_cloud=True,
            stresses=False,
        )[0]
        u = (xyz - point) * [nu, nu, -1] / field.mat["young_mpa"]
        if "products" in c:
            u = np.vstack(
                [u, np.zeros((len(c["scalar_dofs"]) - len(c["field_xyz"]), 3))]
            )
        affine[j] = dict(c, u_mm=u.tolist())
    control = stress(affine)
    return dict(
        point=point,
        cell=i,
        vm=vm(actual),
        stress=actual.tolist(),
        affine_stress=control.tolist(),
        affine_error=float(np.linalg.norm(control - np.diag([0, 0, -1]))),
    )


def run(folder, name, center, radii, orders, depths, probe_points=None):
    c = np.array(center, float)
    field = Transfer(folder, name, c, max(radii))
    for pt in probe_points or []:
        print(json.dumps(probe(field, pt), allow_nan=False), flush=True)
    (load,) = field.job["loads"]
    traction = np.array(load["vector_mpa"])
    for n in orders:
        box = Box(n, field.mat)
        for r in radii:
            s = box.solve(c, np.eye(3), r, field, traction, depths)
            print(
                json.dumps(
                    dict(
                        name=name,
                        n=n,
                        r=r,
                        depths=depths,
                        vm=list(map(vm, s)),
                        traction_error=float(np.linalg.norm(s[0][:, 2] - traction)),
                        stress=np.array(s).tolist(),
                    ),
                    allow_nan=False,
                ),
                flush=True,
            )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Use a fully contained box under a planar +Z loaded face"
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("name")
    parser.add_argument("--center", nargs=3, type=float, required=True)
    parser.add_argument("--radii", nargs="+", type=float, required=True)
    parser.add_argument("--orders", nargs="+", type=int, required=True)
    parser.add_argument("--depths", nargs="+", type=float, required=True)
    parser.add_argument(
        "--probe", dest="probe_points", nargs=3, type=float, action="append"
    )
    run(**vars(parser.parse_args()))
