"""Tests for the frozen line geometry and the independent comparison gates."""

import unittest
import numpy as np
from reserve import positions
from turn_score import verdict


class TestControls(unittest.TestCase):
    def test_positions(self):
        x = np.array(
            [
                [[[s + h, y, 2 * s - h] for s in (0, 1, 3)] for h in (0.5, 1.0)]
                for y in (-2.0, 10.0)
            ]
        )
        saved = x.copy()
        expected = np.array(
            [
                [[[s + h, y, 2 * s - h] for s in (0, 1, 3)] for h in (0.5, 0.75)]
                for y in (1.0, 7.0)
            ]
        )
        np.testing.assert_array_equal(positions(x), expected)
        np.testing.assert_array_equal(x, saved)

    def test_independent_gates(self):
        def field(vm, free=20, d=0.1):
            return dict(
                vm=np.full((2, 2), vm).tolist(),
                free=free,
                checks={"trace": True},
                distance_mm=[[d, 1.0], [d, 0.0]],
                energy_error=0.0005,
            )

        rows = dict(L2q6=field(0.003), Tq4=field(0.002), Tq6=field(0.002))
        refs = {"host": field(0.002, 15), "q8": field(0.002, 15)}
        held = {"L2q6": field(0.006), "Tq6": field(0.004), "P4": field(0.01)}

        def gates():
            return verdict(rows, refs, held, {"passed": True}, [[0.0, 0.0], [0.0, 0.0]])

        g = gates()
        self.assertTrue(g["accuracy_both"] and g["local"] and g["transfer"])
        self.assertFalse(g["strong"])
        held["Tq6"]["vm"][1][1] = 0.006
        self.assertFalse(gates()["transfer"])
        rows["Tq6"]["distance_mm"][0][0] = 0.151
        self.assertFalse(gates()["local"])
        rows["Tq6"]["vm"][0][0] = 0.002001
        self.assertFalse(gates()["accuracy_both"])
        rows["Tq4"]["checks"]["trace"] = False
        self.assertFalse(gates()["numerical"])


if __name__ == "__main__":
    unittest.main()
