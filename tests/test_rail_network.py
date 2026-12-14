"""Simultaneous normal correction on two intersecting rails."""

import sys
import unittest
from itertools import product
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/experiments"))
from network_field import correction
from rail_network import jets


class Network(unittest.TestCase):
    def test_intersecting(self):
        rng = np.random.default_rng(945)
        nodes = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
        for k in range(50):
            a = k % 3
            b = (a + 1) % 3
            d = (a + 2) % 3
            signs = [1 - 2 * bool(k & (1 << i)) for i in range(3)]
            net = rng.normal(size=(3, 3, 3, 3)) * rng.integers(1, 20) + rng.normal(
                size=3
            )
            cell = dict(
                rails=[[(i, signs[i] < 0), (b, signs[b] < 0)] for i in (a, d)], u_mm=net
            )
            p, q = rng.uniform(-10, -2, 2)
            data = []
            for axis, P, Q in [(d, p, q), (a, q, p)]:
                data.extend([P, 0, 0, 0, 1 / Q if signs[axis] > 0 else 0, -1 / Q])
            np.testing.assert_array_equal(correction(cell, data, nodes)[0], 0)
            for i, (axis, other) in enumerate([(a, d), (d, a)]):
                pts = rng.random((8, 3))
                pts[:, axis] = float(signs[axis] < 0)
                pts[:, b] = float(signs[b] < 0)
                t = pts[:, other]
                l = np.stack(
                    [(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)], axis=1
                )
                dl = np.stack([4 * t - 3, 4 - 8 * t, 4 * t - 1], axis=1)
                u = net.transpose(other, axis, b, 3)[:, :: signs[axis], :: signs[b]]
                da = l @ np.einsum("i,kij->kj", [-3, 4, -1], u[:, :, 0])
                db = l @ np.einsum("i,kij->kj", [-2, 2.5, -0.5], u[:, 0, :])
                dt = dl @ u[:, 0, 0]
                actual = db + signs[b] * correction(cell, data, pts)[1][:, :, b]
                expected = (
                    da / data[6 * i]
                    + dt * (data[6 * i + 4] + t * data[6 * i + 5])[:, None]
                )
                np.testing.assert_allclose(actual, expected, atol=1e-10)
        with self.assertRaises(ValueError):
            jets(np.ones((2, 2, 2, 4), dtype=object), [(0, False), (1, False)])


def four_charts(rng, index):
    # Four quadrants of (x*(1+b),y*(1+b),-b*(1-x²)*(1-y²)-b²).
    # Inward b runs from 0 to 2. At b=0 each perimeter edge is a rail.
    shift = rng.integers(-20, 21, 3)
    scale = int(rng.integers(1, 10))
    names = [str(v) for v in rng.permutation(4)]
    parents, interfaces, regions, cells = [], [], [], []

    def face(i, axis, high):
        return dict(
            parent=names[i], axis=axis, upper=high, domain=[[[0, 1], [1, 1]]] * 2
        )

    for i, (ix, iy) in enumerate(product(range(2), repeat=2)):
        controls = []
        for j, k, h in product(range(3), range(3), range(5)):
            x = ix - 1 + j / 2
            y = iy - 1 + k / 2
            b = 2 - h / 2
            d = (4, 2, 1, 0, 0)[h]
            z = -d - b * int(x * x < 1) * int(y * y < 1)
            raw = np.array([x * (1 + b), y * (1 + b), z])
            pt = shift + scale * np.roll(raw, index % 3)
            controls.append([*map(int, 4 * pt), 4])
        knot = [[0, 1]] * 3 + [[1, 1]] * 3
        parents.append(
            dict(
                id=names[i],
                degrees=[2] * 3,
                shape=[3, 3, 5],
                controls=controls,
                knots=[knot, knot, knot[:3] + [[1, 2]] * 2 + knot[3:]],
            )
        )
        regions.append(dict(region=face(i, 2, True)))
        for axis, side in enumerate((ix, iy)):
            regions.append(dict(region=face(i, axis, bool(side))))
            if not side:
                interfaces.append(
                    dict(
                        first=face(i, axis, True),
                        second=face(i + 2 - axis, axis, False),
                        orientation=dict(
                            swap=False, flip_first=False, flip_second=False
                        ),
                    )
                )
        for high in [False, True]:
            rails = (
                [[[axis, bool(side)], [2, True]] for axis, side in enumerate((ix, iy))]
                if high
                else []
            )
            cells.append(
                dict(
                    native_parent_id=names[i],
                    domain=[[0, 1], [0, 1], [0.5, 1] if high else [0, 0.5]],
                    rails=rails,
                    u_mm=np.zeros((27, 3)),
                )
            )
    rng.shuffle(cells)
    return dict(
        parents=parents,
        boundary_regions=regions,
        interfaces=interfaces,
        embedded_edges=[],
    ), dict(sampled_cells=cells, c1_cell_pairs=[])


class Discovery(unittest.TestCase):
    def test_from_contracts(self):
        from prepare_rail_network import prepare

        rng = np.random.default_rng(296)
        for i in range(50):
            body, solution = four_charts(rng, i)
            layers, rows, report = prepare(body, solution)
            self.assertEqual(len(layers), 4)
            self.assertEqual(report["pairs"], 4)
            self.assertEqual(report["untreated"], [])
            for row in rows.values():
                self.assertEqual([row[0], row[6]], [-1, -1])
        body["interfaces"][0]["orientation"]["flip_first"] = True
        with self.assertRaises(ValueError):
            prepare(body, solution)


class SideSupport(unittest.TestCase):
    def test_refuse_lifted_support(self):
        from solve_rail_network import check_supports

        body, space = four_charts(np.random.default_rng(42), 0)
        rows = {i: [] for i, c in enumerate(space["sampled_cells"]) if c["rails"]}
        for entry in body["boundary_regions"]:
            entry["feature"] = str(entry["region"]["axis"])

        def supports(name):
            return {"supports": [{"select": {"feature": name}}]}

        check_supports(body, space, rows, supports("2"))
        for name in ("0", "1", "*"):
            with self.assertRaises(ValueError):
                check_supports(body, space, rows, supports(name))
