"""Paired quadrature, exact moments and sparse scatter checks on physical leaves."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from itertools import product
from pathlib import Path
import subprocess
import unittest

import numpy as np
from scipy import sparse
import physical_grid as pg
import physical_hierarchy as hi
import physical_thb_space as transverse
import physical_thb_integration as rule
from physical_adapt import solve
from test_physical_thb import part

HELPER = (
    Path(__file__).resolve().parents[1] / "target/release/examples/physical-grid-cells"
)


def layouts(frame):
    n = frame["n"]
    band = np.indices(n[1:])[0] == 0
    a = [np.ones(n[1:], bool), hi.split(band, [2, 2])]
    yield transverse.leaves(frame, a)
    # First refine a column, then refine only one end in all directions.
    spatial = [np.broadcast_to(z, (n[0], *z.shape)) for z in a]
    tip = spatial[-1].copy()
    tip[1:] = False
    spatial.append(hi.split(tip, [2, 2, 2]))
    yield hi.leaves(spatial)


def native(cells, frame, lay, q=6, pilots=None):
    start = np.cumsum([0, *map(len, lay["rows"])])
    return rule.native_moments(cells, frame, lay, q, start, HELPER, pilots)


@unittest.skipUnless(HELPER.is_file(), "build --example physical-grid-cells")
class PhysicalMoments(unittest.TestCase):
    def test_seeded_curved_cells_and_rigid_copies(self):
        for seed, moved in product(range(50), [False, True]):
            with self.subTest(seed=seed, moved=moved):
                body, raw, job, _, _, size, alpha = part(seed, moved)
                cells, frame = pg.prepare_grid(body, raw, job, 3, 6, 0.001)
                before = deepcopy(cells)
                pilots = rule.volume_pilots(cells, frame)
                for lay in layouts(frame):
                    start = np.cumsum([0, *map(len, lay["rows"])])
                    ref = np.zeros((start[-1], 125))
                    # Even order avoids putting a station exactly on a dyadic split.
                    samples = rule.add_moments(cells, frame, lay, 6, start, ref)
                    m, count = native(cells, frame, lay, pilots=pilots)
                    self.assertEqual(samples, count)
                    np.testing.assert_allclose(m, ref, rtol=2e-11, atol=1e-13)
                    self.assertAlmostEqual(
                        m[:, 0].sum() / np.prod(size), 1 - alpha / 3, places=11
                    )
                    np.testing.assert_array_equal(m, native(cells, frame, lay)[0])
                for a, b in zip(before, cells):
                    self.assertEqual(a.keys(), b.keys())
                    for key in a:
                        np.testing.assert_equal(a[key], b[key])

    def test_integrate_unit_monomials_on_uniform_leaves(self):
        body, raw, job, _, _, size, _ = part(7, True, False)
        cells, frame = pg.prepare_grid(body, raw, job, 3, 6, 0.001)
        region = np.ones(frame["n"], bool)
        layout = hi.leaves([region, hi.split(region, [2, 2, 2])])
        m, _ = native(cells, frame, layout, 5)
        expected = np.array(
            [
                np.prod(size) / len(m) / np.prod(p)
                for p in product(range(1, 6), repeat=3)
            ]
        )
        np.testing.assert_allclose(m, np.broadcast_to(expected, m.shape), rtol=3e-12)

    def test_rational_and_high_degree_interior(self):
        from affine_space import prepare

        frame = dict(
            n=np.array([3, 3, 3]), axes=np.eye(3), origin=np.zeros(3), h=np.ones(3) / 3
        )
        for degrees in [(4, 3, 2), (1, 2, 4)]:
            ranges = [np.linspace(0, 1, d + 1) for d in degrees]
            net = []
            for x, y, z in product(*ranges):
                weight = 1 + x / 2 + z / 3
                net.append([x * weight, y * weight, z * weight, weight])
            knots = [[[0, 1]] * (d + 1) + [[1, 1]] * (d + 1) for d in degrees]
            parent = dict(
                degrees=degrees,
                controls=net,
                knots=knots,
                shape=[d + 1 for d in degrees],
            )
            c = dict(domain=[[0, 1]] * 3)
            prepare(parent, c)
            for lay in layouts(frame):
                start = np.cumsum([0, *map(len, lay["rows"])])
                ref = np.zeros((start[-1], 125))
                samples = rule.add_moments([c], frame, lay, 6, start, ref)
                m, count = native([c], frame, lay)
                self.assertEqual(samples, count)
                np.testing.assert_allclose(m, ref, rtol=2e-11, atol=1e-13)

    def test_invalid_inputs_never_yield_moments(self):
        body, raw, job, *_ = part(21)
        cells, frame = pg.prepare_grid(body, raw, job, 3, 6, 0.001)
        pilots = rule.volume_pilots(cells, frame)
        layout = next(layouts(frame))
        for bad, msg in [
            (dict(field_weights=-np.array(cells[0]["field_weights"])), "denominator"),
            (dict(field_xyz=np.array(cells[0]["field_xyz"])[:, [1, 0, 2]]), "measure"),
            (dict(field_xyz=np.array(cells[0]["field_xyz"]) + 10), "outside"),
        ]:
            with self.assertRaisesRegex(ValueError, msg):
                native([dict(cells[0], **bad)], frame, layout, pilots=pilots)
        rejected = subprocess.run(
            [HELPER, "--thb-moments"], input=b"bad", capture_output=True
        )
        self.assertNotEqual(rejected.returncode, 0)
        self.assertEqual(rejected.stdout, b"")

    def test_end_to_end_marking(self):
        for moved in [False, True]:
            body, raw, job, *_ = part(11, moved)
            with redirect_stdout(StringIO()):
                ref, fast = [
                    solve(body, raw, job, 3, 8, 2, 6000, kernel=k)
                    for k in (None, HELPER)
                ]
            for key in ("free_dofs", "thb", "thb_splits", "samples"):
                self.assertEqual(fast[key], ref[key])
            self.assertEqual(
                fast["thb_adaptivity"]["stop"], ref["thb_adaptivity"]["stop"]
            )
            np.testing.assert_allclose(
                fast["coefficients"], ref["coefficients"], rtol=1e-9, atol=1e-12
            )


class StencilScatter(unittest.TestCase):
    def test_symmetric_blocks_equal_direct_gradient_sum(self):
        rng = np.random.default_rng(815)
        for seed in range(5):
            n = np.array([4, 3, 5])
            h = rng.uniform(0.2, 2, 3)
            selected = np.argwhere(rng.uniform(size=n) > 0.42)
            touched, inv = np.unique(
                pg.indices(selected, n).ravel(), return_inverse=True
            )
            ids = inv.reshape(-1, 27)
            mat = dict(young_mpa=10000, poisson=0.28)
            xyz = rng.random((len(ids), 3))
            weights = rng.random(len(ids))
            weights[::5] = 0
            powers = np.array(list(product(range(5), repeat=3)))
            m = weights[:, None] * np.prod(xyz[:, None, :] ** powers, axis=2)
            args = (dict(n=n, h=h), mat, m, ids)
            old = pg.assemble(*args)
            new = pg.assemble(*args, stencil=True).tocsr()
            self.assertEqual((new - new.T).nnz, 0)
            self.assertLess(
                sparse.linalg.norm(new - old) / sparse.linalg.norm(old), 1e-12
            )
            u = rng.normal(size=(len(touched), 3))
            # Direct isotropic energy from gradients at the known stations.
            grad = u[ids].transpose(0, 2, 1) @ pg.shapes(xyz, h)[1]
            eps = (grad + grad.transpose(0, 2, 1)) / 2
            E, nu = mat["young_mpa"], mat["poisson"]
            expected = weights @ (
                E
                / (1 + nu)
                * (
                    (eps**2).sum((1, 2))
                    + nu / (1 - 2 * nu) * np.trace(eps, axis1=1, axis2=2) ** 2
                )
            )
            self.assertAlmostEqual(
                (u.ravel() @ (new @ u.ravel())) / expected, 1, places=10
            )
