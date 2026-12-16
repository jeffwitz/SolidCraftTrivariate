"""A physical uniaxial solution on differently parameterized prisms."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from itertools import product
import unittest

import numpy as np
import physical_indicator as diagnostic
from physical_grid import extension, field, solve, shapes


def case(i, rng):
    # Same rectangular material in a random frame. A rational transverse
    # coordinate [2u² + a(v)u(1-u)]/(1+u) with a linear in v.
    # a(0)=0 gives a simple rail. Small positive a(0) compresses it.
    R = np.roll(np.eye(3), i % 3, axis=0)
    if i % 2:
        R = R @ np.array([[-20, 4, 22], [20, -10, 20], [10, 28, 4]]) / 30
    origin = rng.uniform(-20, 20, 3)
    size = 10 ** rng.uniform(-1, 1) * rng.uniform(0.7, 1.3, 3)
    force = rng.uniform(-4, -0.01)
    weight = [1.0, 1.5, 2.0]
    a = [(0.0, 2.0e-6, 1.0)[i % 3], rng.uniform(0.5, 1.9)]
    controls = []
    for j, k, z in product(range(3), range(2), range(2)):
        p = np.array([[0.0, a[k] / 2, 2.0][j], k * weight[j], z * weight[j]])
        controls.append([*(origin * weight[j] + R @ (size * p)), weight[j]])
    name = str(rng.integers(10**8))

    def knots(d):
        return [[0, 1]] * (d + 1) + [[1, 1]] * (d + 1)

    parent = dict(
        id=name,
        shape=[3, 2, 2],
        degrees=[2, 1, 1],
        controls=controls,
        knots=[knots(d) for d in [2, 1, 1]],
    )
    tags = [str(rng.integers(10**8)) for _ in range(6)]
    boundaries = [
        dict(
            feature=tags[2 * k + t],
            region=dict(parent=name, axis=k, upper=bool(t), domain=[knots(0)] * 2),
        )
        for k, t in product(range(3), range(2))
    ]
    body = dict(parents=[parent], boundary_regions=boundaries, interfaces=[])
    mat = dict(young_mpa=rng.uniform(1000, 1e5), poisson=0)
    job = dict(
        material=mat,
        formulation="displacement",
        plan=dict(steps=[]),
        order=8,
        loads=[
            dict(select=dict(feature=tags[-1]), vector_mpa=(R[:, 2] * force).tolist())
        ],
        supports=[dict(select=dict(feature=tags[-2]), components=[0, 1, 2])],
    )
    cells = [dict(native_parent_id=name, domain=[[0, 1]] * 3)]
    return body, cells, job, R, origin, size, force


class PhysicalGrid(unittest.TestCase):
    def test_seeded_uniaxial(self):
        rng = np.random.default_rng(128351)
        for i in range(50):
            body, cells, job, R, origin, size, force = case(i, rng)
            with self.subTest(case=i), redirect_stdout(StringIO()):
                original = deepcopy((body, cells, job))
                sol = solve(body, cells, job, 3, 8, 0.01, diagnostics=diagnostic)
                # Constant uniaxial stress at nu=0 balances every natural face.
                self.assertLess(sol["equilibrium_indicator"]["indicator"], 1e-8)
                diagnostic.sampler(sol)
                self.assertEqual(original, (body, cells, job))
                local = np.vstack([rng.random((16, 3)), [0, 0, 0.4], [0, 0, 1]]) * size
                mat = job["material"]
                u, s = field(sol, origin + local @ R.T, mat)
                expected = np.outer(local[:, 2], R[:, 2]) * force / mat["young_mpa"]
                np.testing.assert_allclose(u, expected, atol=2e-10)
                desired = force * np.outer(R[:, 2], R[:, 2])
                self.assertLess(np.max(abs(s - desired)), 1e-8)
                self.assertAlmostEqual(
                    sol["strain_energy_n_mm"]
                    / (np.prod(size) * force**2 / (2 * mat["young_mpa"])),
                    1.0,
                    places=8,
                )

    def test_extension_preserves_tensor_quadratics(self):
        n = np.array([5, 4, 3])
        frame = dict(n=n, h=np.ones(3))
        m = np.array(
            [
                1 / ((i + 1) * (j + 1) * (k + 1))
                for i, j, k in product(range(5), repeat=3)
            ]
        )
        weights = np.ones(n)
        weights[-1] = 1.0e-6
        E, good = extension(frame, weights.reshape(-1, 1) * m, 0.01)
        self.assertLess(E.shape[1], E.shape[0])
        coords = np.indices(n + 2).reshape(3, -1).T
        for powers in product(range(3), repeat=3):
            values = np.prod(coords**powers, axis=1)
            np.testing.assert_array_equal(E @ values[good], values)

    def test_equidistant_extension_is_symmetric(self):
        n = np.array([6, 6, 3])
        frame = dict(n=n, h=np.ones(3))
        m = np.array(
            [
                1 / ((i + 1) * (j + 1) * (k + 1))
                for i, j, k in product(range(5), repeat=3)
            ]
        )
        w = np.ones(n)
        w[3:, 3:, :] = 1e-6
        with self.assertRaisesRegex(ValueError, "no nearby"):
            extension(frame, w.reshape(-1, 1) * m, 0.01)
        w[3:, 3:, :] = 0
        w[3, 3, :] = 1.0e-6
        E, good = extension(frame, w.reshape(-1, 1) * m, 0.01)
        a = np.arange(E.shape[0]).reshape(n + 2).swapaxes(0, 1).ravel()
        np.testing.assert_allclose(
            E.toarray(),
            E[a, :][:, np.searchsorted(good, a[good])].toarray(),
            atol=1e-12,
        )

    def test_physical_knot_planes(self):
        rng = np.random.default_rng(500)
        net = rng.normal(size=(4, 4, 4, 3))
        for axis in range(3):
            point = rng.random((1, 3))
            sides = []
            for side in [0, 1]:
                part = np.take(net, range(side, side + 3), axis)[:3, :3, :3].reshape(
                    27, 3
                )
                point[0, axis] = 1 - side
                v, d = shapes(point, np.array([2.0, 3.0, 5.0]))
                sides.append(np.vstack([v @ part, d[0].T @ part]))
            np.testing.assert_allclose(*sides, atol=1e-14)

    def test_stale_solution(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from physical_grid import inputs, load_trial

        with TemporaryDirectory() as folder:
            root = Path(folder)
            for name in ("feature", "job"):
                (root / (name + ".json")).write_text("{}")
            path = root / "solution.json"
            path.write_text(json.dumps({"inputs": inputs(root)}))
            load_trial(path)
            (root / "job.json").write_text('{"order":9}')
            with self.assertRaisesRegex(ValueError, "changed"):
                load_trial(path)

    def test_refuse(self):
        body, cells, job, *_ = case(1, np.random.default_rng(3))
        with self.assertRaisesRegex(ValueError, "overlapping"):
            solve(body, cells * 2, job, 3, 8, 0.01)
        with self.assertRaisesRegex(ValueError, "empty clamp"):
            solve(
                body,
                cells,
                dict(
                    job,
                    supports=[dict(components=[0, 1, 2], select=dict(feature="none"))],
                ),
                3,
                8,
                0.01,
            )
        with self.assertRaisesRegex(ValueError, "complete"):
            solve(
                body,
                cells,
                dict(job, supports=[dict(components=[0], select=dict(feature="none"))]),
                3,
                8,
                0.01,
            )
        with self.assertRaisesRegex(ValueError, "resolved"):
            extension(dict(n=np.array([2] * 3), h=np.ones(3)), np.zeros((8, 125)), 0.1)
