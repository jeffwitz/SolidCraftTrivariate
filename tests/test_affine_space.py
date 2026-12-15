"""Physical affine reproduction on unequal rational trace representations."""

import unittest
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from affine_space import (
    prepare,
    reduce_space,
    basis,
    grid,
    evaluate_field,
    integration,
    assemble,
    conditions,
)
from affine_balance import balance


def pair(scale, offset, rotation, ratio):
    parents = []
    cells = []
    for i, degree in enumerate(([2, 2, 2], [3, 3, 2])):
        a, b, d = degree
        x = grid(*[np.linspace(0, 1, k + 1) for k in degree])
        w = 1 + i * ratio * x[:, 1]
        # Multiply the linear Y coordinate by the linear denominator
        # in Bernstein coefficients, then elevate both to the same degree.
        v = np.arange(b + 1)
        coeff = v / b + i * ratio * v * (v - 1) / (b * (b - 1))
        x[:, 1] = np.tile(np.repeat(coeff, d + 1), a + 1) / w
        x[:, 0] += i
        pts = scale * np.roll(x, rotation, axis=1) + offset
        p = dict(
            id=i,
            degrees=degree,
            shape=np.add(degree, 1).tolist(),
            knots=[[[0, 1]] * (k + 1) + [[1, 1]] * (k + 1) for k in degree],
            controls=np.column_stack([pts * w[:, None], w]).tolist(),
        )
        c = dict(domain=[[0, 1]] * 3, native_parent_id=i, rails=[])
        prepare(p, c)
        parents.append(p)
        cells.append(c)

    def region(i, k, t):
        return dict(parent=i, axis=k, upper=t, domain=[[[0, 1], [1, 1]]] * 2)

    boundary = [
        dict(feature="start" if i == 0 else "end", region=region(i, 0, i))
        for i in [0, 1]
    ]
    for i in [0, 1]:
        for k in [1, 2]:
            for t in [0, 1]:
                boundary.append(dict(feature="side", region=region(i, k, t)))
    body = dict(
        parents=parents,
        boundary_regions=boundary,
        interfaces=[
            dict(
                first=region(0, 0, 1),
                second=region(1, 0, 0),
                orientation=dict(swap=False, flip_first=False, flip_second=False),
            )
        ],
    )
    return body, cells


class Affine(unittest.TestCase):
    def test_patch(self):
        rng = np.random.default_rng(81452)
        for i in range(50):
            body, cells = pair(
                rng.uniform(0.25, 10), rng.uniform(-8, 8, 3), i % 3, rng.uniform(0.1, 2)
            )
            p, _, diag = reduce_space(body, cells, i % 2)
            self.assertLess(diag["affine"], 1e-10)
            self.assertEqual(diag["mixed"], 1)
            for c in cells:
                r = rng.uniform(0.01, 0.99, (17, 3))
                _, d, j = basis(c, r)
                np.testing.assert_allclose(
                    np.linalg.det(j), np.linalg.det(j)[0], rtol=1e-10
                )
                u = np.array(c["field_xyz"])
                c["u_mm"] = (u * [0.3, 0.3, -1] / 1000).tolist()
                stress = evaluate_field(
                    c, r, dict(young_mpa=1000, poisson=0.3), stresses=True
                )[1]
                np.testing.assert_allclose(
                    stress,
                    np.broadcast_to(np.diag([0, 0, -1]), stress.shape),
                    atol=1e-10,
                )

    def test_equilibrium(self):
        body, cells = pair(1, np.zeros(3), 0, 1)
        p, _, _ = reduce_space(body, cells, False)
        job = dict(
            supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
            loads=[dict(select=dict(feature="end"), vector_mpa=[1, 0, 0])],
            material=dict(young_mpa=1000, poisson=0),
            order=8,
        )
        p, f = conditions(body, cells, job, p)
        k = assemble(cells, p.shape[0], job["material"], 12)
        k, f = balance(body, cells, job, k, f, 1, 12)
        u = np.zeros((p.shape[0], 3))
        for c in cells:
            u[c["scalar_dofs"], 0] = np.array(c["field_xyz"])[:, 0] / 1000
        np.testing.assert_allclose(
            p.T @ (k @ u.ravel() - f).reshape(-1, 3), 0, atol=1e-10
        )

    def test_refusals(self):
        b, c = pair(1, np.zeros(3), 0, 1)
        c[1]["field_xyz"][0][0] += 0.1
        with self.assertRaises(ValueError):
            reduce_space(b, c, False)
        with self.assertRaises(ValueError):
            list(integration(dict(rails=[], singular_vertex=[0, 0, 0]), 4))
        for desc in [
            dict(rails=[[[0, True], [1, False]]]),
            dict(rails=[], singular_corners=[[False, True, True]]),
        ]:
            ws = list(integration(desc, 5))
            self.assertAlmostEqual(sum(w.sum() for x, w in ws), 1.0)
            np.testing.assert_allclose(sum(w @ x for x, w in ws), 0.5)

    def test_equilibrated_stress(self):
        from affine_equilibrium import reconstruct, rule

        x, w = rule(4, 3)
        x = x * [2, 2, 1] - 1
        stress = np.zeros((len(x), 3, 3))
        stress[:, 0, 0] = x[:, 0]
        stress[:, 0, 2] = stress[:, 2, 0] = -x[:, 2]
        stress[:, 2, 2] = -1
        mat = dict(young_mpa=1000, poisson=0.3)
        for t in np.linspace(0.1, 5, 50):
            coeff, gap = reconstruct(x, w, stress * t, [0, 0, -t], mat)
            self.assertLess(gap, 1e-12)
            np.testing.assert_allclose(
                sum(coeff[i + 1, :, i] for i in range(3)), 0, atol=1e-12
            )
            np.testing.assert_allclose(coeff[0, :, 2], [0, 0, -t], atol=1e-12)
        _, gap = reconstruct(x, w, stress, [0, 0, 1], mat)
        self.assertGreater(gap, 0.001)
        with self.assertRaises(ValueError):
            reconstruct(x[:1], w[:1], stress[:1], [0, 0, 1], mat)


class Mixed(unittest.TestCase):
    def test_map_control(self):
        from affine_balance import jump
        from affine_mixed import operator, project_mixed

        rng = np.random.default_rng(216808)
        for i in range(50):
            scale = rng.uniform(0.25, 10)
            shift = rng.uniform(-3, 3, 3)
            axis = i % 3
            body, cells = pair(scale, shift, axis, rng.uniform(0.1, 2))
            # Reparameterize the same two boxes. X = 1 + e*t + (1-e)*t².
            e = 10 ** rng.uniform(-4, -3)
            par = body["parents"][1]
            v = np.asarray(par["controls"]).reshape(4, -1, 4)
            t = np.arange(4)
            x = 1 + e * t / 3 + (1 - e) * t * (t - 1) / 6
            v[:, :, axis] = (shift[axis] + scale * x[:, None]) * v[:, :, 3]
            par["controls"] = v.reshape(-1, 4).tolist()
            prepare(par, cells[1])
            from affine_mixed import enrich_transverse

            self.assertEqual(
                enrich_transverse(cells, {p["id"]: p for p in body["parents"]}), 1
            )
            self.assertEqual(cells[1]["field_degrees"], [4, 3, 2])
            p, _, _ = reduce_space(body, cells, False)
            factors = []
            base = jump(body, cells, p.shape[0], 6, factors=factors)
            self.assertEqual(len(factors), 1)
            center = jump(body, cells, p.shape[0], 6, center=True)
            b = operator(factors, p.shape[0], 1)[::3, ::3]
            np.testing.assert_allclose(
                (b.T @ b + base).toarray(),
                center.toarray(),
                atol=1e-12 * abs(center).max(),
            )
            modes = np.ones((p.shape[0], 4))
            for c in cells:
                modes[c["scalar_dofs"], 1:] = (
                    np.asarray(c["field_xyz"]) - shift
                ) / scale
            self.assertLess(np.linalg.norm(b @ modes) / np.linalg.norm(b.data), 1e-11)

            direction = np.eye(3)[axis]
            job = dict(
                supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
                loads=[dict(select=dict(feature="end"), vector_mpa=direction)],
                material=dict(young_mpa=1000, poisson=0),
                order=8,
            )
            p, f = conditions(body, cells, job, p)
            k = assemble(cells, p.shape[0], job["material"], 12)
            k, f = balance(body, cells, job, k, f, 1, 12)
            result, u = project_mixed(k, f, p, factors, 1000)
            np.testing.assert_allclose(
                u.reshape(-1, 3),
                modes[:, axis + 1, None] * scale * direction / 1000,
                atol=1e-9 * scale,
            )
            self.assertEqual(result["free_dofs"], p.shape[1] * 3)

    def test_no_collapse(self):
        from affine_balance import jump
        from affine_mixed import factor

        body, cells = pair(1, np.zeros(3), 0, 1)
        p, _, _ = reduce_space(body, cells, False)
        factors = []
        jump(body, cells, p.shape[0], 6, factors=factors)
        self.assertEqual(factors, [])
        with self.assertRaises(ValueError):
            factor(np.eye(2), np.ones(2), np.array([0, 1]), 1)

    def test_curved_rotated_maps(self):
        from affine_mixed import enrich_transverse
        from copy import deepcopy

        rng = np.random.default_rng(70617)
        for i in range(50):
            body, cells = pair(1, np.zeros(3), 0, rng.uniform(0.25, 1.5))
            par = body["parents"][1]
            # Polynomial extrusion with a parabolic wall, either end compressed.
            d = i % 3
            degrees = np.array([3, 3, 2])
            idx = grid(*[np.arange(n + 1) for n in degrees])
            xyz = idx / degrees
            arm = (d + 1) % 3
            t = idx[:, d]
            m = degrees[d]
            if i % 2:
                t = m - t
            e = 10 ** rng.uniform(-5, -3)
            r = e * t / m + (1 - e) * t * (t - 1) / (m * (m - 1))
            xyz[:, d] = 1 - r if i % 2 else r
            j = idx[:, arm]
            n = degrees[arm]
            xyz[:, d] += rng.uniform(-0.3, 0.3) * j * (j - 1) / (n * (n - 1))
            rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            xyz = rng.uniform(0.1, 20) * xyz @ rot + rng.normal(size=3)
            par["controls"] = np.column_stack([xyz, np.ones(len(xyz))]).tolist()
            c = cells[1]
            prepare(par, c)
            saved = deepcopy(par)
            samples = rng.uniform(0.05, 0.95, (23, 3))
            val, _, jac = basis(c, samples)
            pos = val @ c["field_xyz"]
            self.assertEqual(enrich_transverse([c], {par["id"]: par}), 1)
            degrees[d] += 1
            self.assertEqual(c["field_degrees"], degrees.tolist())
            self.assertEqual(saved, par)
            val, _, dj = basis(c, samples)
            np.testing.assert_allclose(val @ c["field_xyz"], pos, atol=1e-11)
            np.testing.assert_allclose(dj, jac, atol=1e-10)
