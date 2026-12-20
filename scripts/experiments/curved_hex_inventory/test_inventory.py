"""Manufactured closed cubes, affine singular-value oracles and refusals."""

from fractions import Fraction as Q
import unittest
import numpy as np
import bounds
from topology import compare, components, faces


def box(a, shift=0):
    controls = [[*(np.array(a, object) @ x + shift), 1] for x in np.ndindex(2, 2, 2)]
    return np.array(controls, object).reshape(2, 2, 2, 4)


def proof(net):
    return bounds.classify(net, "regular", [Q(1)] * 3, True)


class Inventory(unittest.TestCase):
    def test_affine_oracle(self):
        rng = np.random.default_rng(20261219)
        for _ in range(50):
            d = [int(x) for x in rng.integers(1, 501, 3)]
            a = np.diag(d).astype(object)
            result = proof(box(a))
            self.assertEqual(result, proof(box(7 * np.roll(a, 1, axis=0), -15) * 3))
            for cap, r in result.items():
                if "n" in r:
                    lengths = [Q(x, n) for x, n in zip(d, r["n"])]
                    self.assertLessEqual(max(lengths) / min(lengths), Q(r["bound"]))
                    self.assertLessEqual(Q(r["bound"]), cap)
                if r["action"] == "repair":
                    self.assertGreater(max(d), cap * min(d) * 16)

    def test_budget_and_angle(self):
        self.assertEqual(
            proof(box(np.diag([100, 1, 1]).tolist()))[50]["action"], "split"
        )
        self.assertEqual(
            proof(box(np.diag([1000, 1, 1]).tolist()))[50]["reason"], "budget"
        )
        skew = box([[1, 60, 0], [0, 1, 0], [0, 0, 1]])
        self.assertEqual(proof(skew)[50]["reason"], "angle")

    def test_incomplete_and_singular(self):
        net = box(np.eye(3, dtype=int).tolist())
        net[1, 1, 1] *= 5
        self.assertEqual(proof(net)[50]["action"], "unknown")
        for full, want in [(True, "singular"), (False, "unknown")]:
            self.assertEqual(
                bounds.classify(net, "simple_edges", [], full)[50]["action"], want
            )

    def test_bad_weight(self):
        net = box(np.eye(3, dtype=int).tolist())
        net[0, 0, 0, -1] = -1
        with self.assertRaises(ValueError):
            proof(net)

    def test_missing_trace(self):
        with self.assertRaises(ValueError):
            faces(
                dict(interfaces=[], boundary_regions=[]),
                [dict(native_parent_id="p", domain=((0, 1),) * 3)],
            )

    def test_swapped_traces(self):
        plans = [dict(n=(1, 2, 4)), dict(n=(4, 1, 2)), {}, {}]
        links = [((0, 0, 1), (1, 1, 0), s) for s in (False, True)]
        self.assertEqual(compare(plans, links)[0], ["conflict", "match"])
        self.assertEqual(components([0, 1, 3], links), [[0, 1], [3]])
