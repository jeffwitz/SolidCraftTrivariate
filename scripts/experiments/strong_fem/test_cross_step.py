"""Checks independent of the mechanical comparisons on the two frozen parts."""

from copy import deepcopy
from fractions import Fraction as F
import random
import unittest
import numpy as np
from cross_geometry import parse, commands, sections
from cross_body import assemble
from cross_trace import check_map, layers, transfer, homogeneous
from cross_sites import probes
from shoulder import evaluate


def circle(d):
    # The homogeneous residual is degree at most four. The eight arcs must
    # run counterclockwise and form one circuit with exactly one positive-X ray.
    endpoints = {}
    for t in sections(d)[0]:
        if t["d"][1] != 2:
            continue

        def radial(v):
            x, y, w = homogeneous(t, F(0), v)
            a, b = x / w - d["x"], y / w - d["y"]
            if a * a + b * b != d["r"] ** 2:
                raise ValueError("not a circle")
            return a, b

        p, *_, q = [radial(F(j, 4)) for j in range(5)]
        if p in endpoints or p[0] * q[1] <= p[1] * q[0]:
            raise ValueError("invalid arc")
        endpoints[p] = q
    first = current = (d["r"], 0)
    while endpoints:
        current = endpoints.pop(current)
    if current != first:
        raise ValueError("open arc chain")


class CrossTests(unittest.TestCase):
    def test_seeded_arcs(self):
        rng = random.Random(24122026)
        for i in range(50):
            cmd = commands("diameter")
            r, delta = rng.choice([(4, 0), (5, 3), (13, 5), (17, 8)])
            g = r + rng.randint(3, 10)
            x, y = g + rng.randint(3, 12), g + rng.randint(4, 17)
            cmd[0]["params"].update(length=x + 3 * g, width=y + 2 * g)
            cmd[1]["params"].update(
                corner=[x + delta, y - g, 8], length=2 * g - delta, width=2 * g
            )
            cmd[2]["params"].update(base=[x, y, 0], radius=r)
            d = parse(cmd)
            circle(d)
            low, high, links = sections(d)
            for a, b, stop in links:
                check_map(low[a], high[b], stop)
            self.assertEqual(len(assemble(d)["parents"]), len(low) + len(high))

    def test_recipe_refusals(self):
        for update in (
            dict(base=[19, 16, 0]),
            dict(base=[23, 16, 0]),
            dict(height=8),
            dict(radius=9),
            dict(operation="join"),
        ):
            cmd = commands("diameter")
            cmd[-1]["params"].update(update)
            backup = deepcopy(cmd)
            with self.assertRaises(ValueError):
                parse(cmd)
            self.assertEqual(backup, cmd)

    def test_rational_and_incomplete_contacts(self):
        d = parse(commands("chord"))
        low, high, links = sections(d)
        i, j, stop = links[0]
        bad = deepcopy(high[j])
        for a in range(3):
            bad["net"][1][a] *= 2
        with self.assertRaises(ValueError):
            check_map(low[i], bad, stop)
        p, q, *_ = layers(d, 3, False)["layers"]
        with self.assertRaises(ValueError):
            transfer(p, q, links[:-1])
        q.grids[j][0].remove(F(1, 3))
        with self.assertRaisesRegex(ValueError, "coarse break"):
            transfer(p, q, links)

    def test_random_field_between_nodes(self):
        rng = np.random.default_rng(20261224)
        for k in ("diameter", "chord"):
            d = parse(commands(k))
            circle(d)
            st = layers(d, 3, False)
            p, q, *_ = st["layers"]
            master = rng.normal(size=len(p.free))
            slave = st["T"] @ master

            # Reuse physical point inversion from the postprocessor,
            # independent of the parameter links used by the transfer.
            def sample(plane, values, xy):
                raw = np.tile(plane.P @ values, (1, 3, 1))
                return evaluate(
                    plane, np.array([0.0, 1.0]), raw, np.array([*xy, 0.37])
                )[0][0]

            for x, y, z in probes(k):
                if z > d["H"]:
                    self.assertAlmostEqual(
                        sample(p, master, (x, y)), sample(q, slave, (x, y)), places=10
                    )
            aligned = layers(d, 3, True)
            self.assertTrue(np.all(aligned["T"].data == 1))
