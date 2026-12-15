"""Independent stress oracle on identical two-box domains in three chart classes."""

import numpy as np
import unittest
from test_affine_space import pair
from affine_space import prepare, reduce_space, basis, integration, rule
from trace_lift import stiffness
from physical_products import products, independent


def domains(e, rotation=0, scale=1.0, origin=None, ratio=0.5, layer=False):
    if not 0 <= e <= 1:
        raise ValueError("inverted chart")
    origin = np.zeros(3) if origin is None else origin
    body, cells = pair(scale, origin, rotation, ratio)
    # x=1+t-(1-e)*t*(1-t)*(1-y), W=1+ratio*y. For e=0 the
    # determinant t*2*(1-y)+y vanishes only along t=y=0.
    par = body["parents"][1]
    h = np.array(par["controls"]).reshape(4, 4, 3, 4)
    i = np.arange(4)
    f = i / 3 - i * (i - 1) / 6
    w = 1 - i / 3 + ratio * f
    if layer:
        if e == 0:
            raise ValueError("collapsed face outside test")
        w = 1 + ratio * i / 3
    h[:, :, :, rotation] -= scale * (1 - e) * f[:, None, None] * w[None, :, None]
    par["controls"] = h.reshape(-1, 4).tolist()
    prepare(par, cells[1])
    if not e:
        cells[1]["rails"] = [[[0, False], [1, False]]]
    return body, cells


def space(c, x, p, rich, grad=True):
    v, d, j = basis(c, x)
    a = p[c["scalar_dofs"]]
    xyz = v[:, : len(c["field_xyz"])] @ c["field_xyz"]
    g = np.einsum("ni,qnj->qij", a, d @ np.linalg.inv(j)) if grad else None
    val = v @ a
    if rich:
        val, g = products(val, g, xyz)
    return xyz, val, g, j


def stress(x):
    # Unit curvature times Young modulus, plus uniform axial compression.
    s = np.zeros((len(x), 3, 3))
    s[:, 0, 0] = 0.5 - x[:, 2]
    s[:, 2, 2] = -1
    return s


def solve(e, rich, smooth, q=8, layer=False):
    body, cells = domains(e, layer=layer)
    p, joins, _ = reduce_space(body, cells, smooth, rails=e == 0)
    if rich == "local":
        from physical_products import choose, attach

        p = attach(cells, p, *choose(cells, p, True))
        rich = False
    p = p.toarray()
    samples = []
    for c in cells:
        x, _ = rule(6, 3)
        _, v, g, _ = space(c, x, p, rich)
        samples.extend([v, *g.transpose(2, 0, 1)])
    t = independent(np.vstack(samples))
    n = t.shape[1]
    k = np.zeros((3 * n, 3 * n))
    f = np.zeros((n, 3))
    mat = dict(young_mpa=1000, poisson=0.3)
    uv, wt = rule(q, 2)
    for i, c in enumerate(cells):
        for x, w in integration(c, q):
            _, _, g, j = space(c, x, p, rich)
            det = np.linalg.det(j)
            if np.any(det <= 0):
                raise ValueError("fold")
            k += stiffness(np.einsum("ni,qnj->qij", t, g), w * det, mat)
        for axis in (0, 2):
            for side in [i] if axis == 0 else [0, 1]:
                xyz, v, _, j = space(
                    c, np.insert(uv, axis, side, axis=1), p, rich, False
                )
                area = (2 * side - 1) * np.cross(
                    j[:, :, (axis + 1) % 3], j[:, :, (axis + 2) % 3]
                )
                f += (v @ t).T @ (
                    wt[:, None] * np.einsum("qij,qj->qi", stress(xyz), area)
                )
    # Pure traction: solve modulo the six rigid modes. No exact displacement lifting.
    lam, z = np.linalg.eigh(k)
    if not (abs(lam[:6]).max() < 1e-9 * lam[-1] and lam[6] > 1e-9 * lam[-1]):
        raise ValueError("unexpected kernel")
    u = z[:, 6:] @ ((z[:, 6:].T @ f.ravel()) / lam[6:])
    residual = np.linalg.norm(k @ u - f.ravel()) / np.linalg.norm(f)
    err = 0
    for c in cells:
        xyz, _, g, _ = space(c, rule(7, 3)[0], p, rich)
        d = (t @ u.reshape(-1, 3)).T @ g
        eps = (d + d.transpose(0, 2, 1)) / 2
        s = (
            1000
            / 1.3
            * (
                eps
                + 0.3 / 0.4 * np.trace(eps, axis1=1, axis2=2)[:, None, None] * np.eye(3)
            )
        )
        err = max(err, np.max(abs(s - stress(xyz))))
    return n, len(joins), float(residual), float(err)


if __name__ == "__main__":
    for e in [1, 1e-5, 0]:
        for smooth in (False, True):
            for rich in (False, True):
                print("case", e, smooth, rich, solve(e, rich, smooth), flush=True)


class ProductTests(unittest.TestCase):
    def test_local_traction(self):
        _, _, res, err = solve(1e-4, "local", False, 12, True)
        self.assertLess(res, 1e-10)
        self.assertLess(err, 1e-8)

    def test_pure_traction(self):
        for e in [1, 1e-5, 0]:
            q = 12 if e == 0 else 8
            for rich in [False, True]:
                _, _, res, err = solve(e, rich, False, q)
                self.assertLess(res, 1e-10)
                if rich or e == 1:
                    self.assertLess(err, 1e-8)
                else:
                    self.assertGreater(err, 0.01)

    def test_coordinates(self):
        # Recover all six quadratic monomials from products of global fields.
        from affine_space import affine_pivots

        rng = np.random.default_rng(216808)
        for i in range(50):
            scale = rng.uniform(0.25, 10)
            shift = rng.uniform(-2, 2, 3)
            body, cells = domains(
                (0, 1e-5, 1)[i % 3], (i // 3) % 3, scale, shift, rng.uniform(0.1, 2)
            )
            p, _, _ = reduce_space(body, cells, True, rails=i % 3 == 0)
            coords = np.empty((p.shape[0], 3))
            for c in cells:
                coords[c["scalar_dofs"]] = c["field_xyz"]
            _, idx = affine_pivots(p, coords)
            for c in cells:
                r = rng.uniform(0.04, 0.96, (23, 3))
                xyz, v, g, _ = space(c, r, p.toarray(), True)
                for k in range(3):
                    sel = slice((k + 1) * p.shape[1], (k + 2) * p.shape[1])
                    np.testing.assert_allclose(
                        v[:, sel] @ coords[idx], xyz[:, k, None] * xyz, atol=1e-9
                    )
                    exact = xyz[:, :, None] * np.eye(3)[k] + xyz[
                        :, k, None, None
                    ] * np.eye(3)
                    np.testing.assert_allclose(
                        coords[idx].T @ g[:, sel], exact, atol=1e-8
                    )

    def test_coupled_derivatives(self):
        from copy import deepcopy
        from physical_products import attach

        body, cells = pair(1, np.zeros(3), 0, 1)
        par = deepcopy(body["parents"][0])
        par["id"] = 1
        for pt in par["controls"]:
            pt[0] += pt[3]
        body["parents"][1] = par
        prepare(par, cells[1])
        p, joins, _ = reduce_space(body, cells, True)
        self.assertEqual(len(joins), 1)
        p = attach(cells, p, np.arange(3 * p.shape[1])).toarray()
        traces = []
        for i, c in enumerate(cells):
            r = np.insert(rule(5, 2)[0], 0, 1 - i, axis=1)
            v, d, j = basis(c, r)
            m = p[c["scalar_dofs"]]
            traces.append((v @ m, m.T @ (d @ np.linalg.inv(j))))
        for a, b in zip(*traces):
            np.testing.assert_allclose(a, b, atol=1e-10)

    def test_refusals(self):
        from physical_products import choose

        with self.assertRaises(ValueError):
            domains(-1)
        with self.assertRaises(ValueError):
            independent(np.zeros((10, 2)))
        body, cells = domains(1)
        p, _, _ = reduce_space(body, cells, False)
        with self.assertRaises(ValueError):
            choose(cells, p)

    def test_selected_supports(self):
        from physical_products import choose, attach
        from affine_space import conditions_load, conditions

        rng = np.random.default_rng(216808)
        for i in range(50):
            scale = rng.uniform(0.25, 10)
            shift = rng.uniform(-2, 2, 3)
            axis = i % 3
            body, cells = pair(scale, shift, axis, rng.uniform(0.1, 2))
            par = body["parents"][1]
            h = np.array(par["controls"]).reshape(4, 4, 3, 4)
            t = np.arange(4)
            e = 10 ** rng.uniform(-5, -3)
            x = 1 + e * t / 3 + (1 - e) * t * (t - 1) / 6
            h[:, :, :, axis] = (shift[axis] + scale * x[:, None, None]) * h[:, :, :, 3]
            par["controls"] = h.reshape(-1, 4).tolist()
            prepare(par, cells[1])
            p, _, _ = reduce_space(body, cells, False)
            job = dict(
                supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
                loads=[dict(select=dict(feature="end"), vector_mpa=np.eye(3)[axis])],
                order=6,
            )
            p, f = conditions(body, cells, job, p)
            keys = choose(cells, p)
            self.assertGreater(len(keys), 0)
            extended = attach(cells, p, keys)
            _, load = conditions_load(body, cells, job, extended)
            np.testing.assert_allclose(load[: len(f)], f, atol=1e-12)
            traces = []
            for side, c in enumerate(cells):
                a = extended[c["scalar_dofs"]].toarray()
                face = np.insert(rule(5, 2)[0], 0, 1 - side, axis=1)
                traces.append(basis(c, face)[0] @ a)
                if side == 0:
                    face[:, 0] = 0
                    np.testing.assert_allclose(basis(c, face)[0] @ a, 0, atol=1e-11)
            np.testing.assert_allclose(*traces, atol=1e-10)

    def test_protected_decomposition(self):
        from physical_products import attach
        from affine_space import affine_pivots

        rng = np.random.default_rng(216809)
        for i in range(50):
            body, cells = domains(
                (0, 1e-5, 1)[i % 3],
                (i // 3) % 3,
                rng.uniform(0.25, 10),
                rng.normal(size=3),
                rng.uniform(0.1, 2),
            )
            p, _, _ = reduce_space(body, cells, True, rails=i % 3 == 0)
            coords = np.empty((p.shape[0], 3))
            for c in cells:
                coords[c["scalar_dofs"]] = c["field_xyz"]
            _, idx = affine_pivots(p, coords)
            center = coords.mean(0)
            xyz = coords[idx] - center
            keys = rng.permutation(p.shape[1] * 3)
            chosen, omitted = np.array_split(keys, 2)
            ext = attach(cells, p, chosen, omitted).toarray()
            coeff = np.zeros((ext.shape[1], 6))
            coeff[-6:] = np.eye(6)
            a, b = np.triu_indices(3)
            for k, key in enumerate(chosen):
                r, t = divmod(key, 3)
                weight = 0.5 * ((t == a) * xyz[r, b] + (t == b) * xyz[r, a])
                coeff[p.shape[1] + k] = weight
                coeff[r] += weight * xyz[r, t]
            for c in cells:
                r = rng.uniform(0.05, 0.95, (19, 3))
                v, d, j = basis(c, r)
                dofs = ext[c["scalar_dofs"]] @ coeff
                net = np.array(c["field_xyz"])
                x = v[:, : len(net)] @ (net - center)
                exact = x[:, a, None] * np.eye(3)[b] + x[:, b, None] * np.eye(3)[a]
                np.testing.assert_allclose(v @ dofs, x[:, a] * x[:, b], atol=1e-9)
                np.testing.assert_allclose(
                    dofs.T @ (d @ np.linalg.inv(j)), exact, atol=1e-8
                )
