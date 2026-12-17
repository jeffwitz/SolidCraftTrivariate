"""One-sided exact elasticity patch with two components, including inside one leaf."""

from fractions import Fraction as Q
import random
import unittest

import numpy as np
from mixed_physical import grids, integrate, solve
from mixed_separated import prepare, solve_components, extension, sample
from physical_grid import OFF
from test_mixed_cover import X, A, B, constant, model


def bars(a, b, scale, shift, turn):
    rows = [(X, A, constant(a), A, B), (X, constant(b), B, A, B)]
    m = model(
        [
            [
                [scale * v + d for v in curve]
                for curve, d in zip(
                    row, (shift[0], shift[1], shift[1], shift[2], shift[2])
                )
            ]
            for row in rows
        ],
        scale,
        shift,
        turn,
    )
    m["volume"] = float((1 + a - b) * scale**3)
    return m


def patch(
    n=4,
    local=False,
    a=Q(9, 20),
    b=Q(11, 20),
    scale=1,
    shift=(0, 0, 0),
    turn=0,
    negative=False,
):
    m = bars(a, b, scale, shift, turn)
    grid = grids(m, n, local)
    job = dict(
        formulation="displacement",
        order=16,
        material=dict(young_mpa=1000.0, poisson=0.0),
        supports=[dict(select=dict(feature="start"), components=[0, 1, 2])],
        loads=[dict(select=dict(feature="end"), vector_mpa=-m["axes"][:, 2])],
        plan=dict(steps=[]),
    )
    system = prepare(m, grid)
    # Test-only selective end pressure. Deliberately keep both clamps.
    for f, frags in zip(system["F"], system["indices"]):
        for i, j in enumerate(frags):
            if system["origins"][j] == {1}:
                f[i] = 0
            else:
                assert system["origins"][j] == {0}
    out, u = solve_components(system, job)
    # Probe inside the gap-straddling leaf on opposite sides in material.
    normal = m["axes"][:, 2]
    xyz, disp, stress = sample(
        system, u, job["material"], [0, 1], [[0.4, 0.99, 0.7], [0.4, 0.01, 0.7]]
    )
    np.testing.assert_allclose(
        disp, [-0.7 * scale / 1000 * normal, np.zeros(3)], atol=scale * 1.0e-11, rtol=0
    )
    np.testing.assert_allclose(
        stress, [-np.outer(normal, normal), np.zeros((3, 3))], atol=1.0e-8, rtol=0
    )
    e = float(a) * scale**3 / 2000
    err = abs(out["strain_energy_n_mm"] / e - 1)
    assert err < 1e-8, err
    defect = 0.0
    for d, ((op, ids), frags) in enumerate(zip(system["trans"], system["indices"])):
        vals = (op @ u)[ids]
        # Independent cardinal reproduction at the sites of each local spline.
        lay = grid[2]
        cells = lay["rows"][d][system["leaves"][frags] - lay["offsets"][d]]
        loaded = np.array([0 in system["origins"][j] for j in frags])
        exact = np.zeros_like(vals)
        exact[:, :, 2] = (
            -loaded[:, None].astype(float)
            * (cells[:, 2:] + OFF[:, 2] - 0.5)
            * scale
            / (1000 * grid[1][d].shape[2])
        )
        defect = max(defect, float(np.max(abs(vals - exact), initial=0) * 1000 / scale))
    assert defect < 1.0e-8, defect
    result = dict(
        free=out["free_dofs"],
        energy=out["strain_energy_n_mm"],
        relative_energy=err,
        cardinal_defect=defect,
    )
    if negative:
        assert n == 4 and not local
        q = integrate(m, grid)
        q[1][0][grid[2]["rows"][0][:, 1] >= 2] = 0
        shared = solve(grid, q, job)
        result.update(
            shared_energy=shared["strain_energy_n_mm"], shared_free=shared["free_dofs"]
        )
    return result


def generate(seed, count):
    rng = random.Random(seed)
    for i in range(count):
        yield patch(
            n=rng.randint(4, 5),
            local=bool(i % 2),
            a=Q(rng.randrange(41, 49), 100),
            b=Q(rng.randrange(52, 60), 100),
            scale=rng.randint(1, 8),
            shift=[rng.randint(-30, 30) for _ in range(3)],
            turn=i % 3,
        )


class Separated(unittest.TestCase):
    def test_patch(self):
        for n in (4, 5):
            for loc in (False, True):
                patch(n, loc, negative=n == 4 and not loc)

    def test_family(self):
        self.assertEqual(len(list(generate(0xC36A2609, 50))), 50)

    def test_unsupported_island(self):
        m = bars(Q(9, 20), Q(11, 20), 1, (0, 0, 0), 0)
        m["sections"][1][3] = constant(Q(1, 8))
        m["volume"] = float(Q(9, 20) * (1 + Q(7, 8)))
        with self.assertRaisesRegex(ValueError, "unclamped material"):
            prepare(m, grids(m, 4, False))

    def test_no_donors_across_void(self):
        with self.assertRaisesRegex(ValueError, "isolated weak"):
            extension(
                np.array([[0, 0, 0], [1, 1, 1]]),
                [[0], [1]],
                [[0], [1]],
                {},
                np.array([1.0, 1.0e-5]),
            )
        with self.assertRaisesRegex(ValueError, "affine donors"):
            extension(
                np.array([[0, 0, 0], [1, 1, 1]]),
                [[0], [0]],
                [[0, 1]],
                {},
                np.array([1.0, 1.0e-5]),
            )
