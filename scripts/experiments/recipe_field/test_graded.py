import unittest
import numpy as np
from graded import grade, plan, turning, Size
from space import Space
from test_field import pair
from nesting import inclusion


class TestGrading(unittest.TestCase):
    def test_faces(self):
        # Connected strip with a branch and a disconnected cell. No global plane.
        old = np.array([2, 0, 0, 0, 0, 0, 0])
        edges = np.array([[0, 1], [1, 2], [2, 3], [3, 4], [1, 5]])
        want = [3, 2, 1, 0, 0, 1, 0]
        for ed in (edges, edges[::-1, ::-1]):
            np.testing.assert_array_equal(grade(old, ed, [0]), want)
        np.testing.assert_array_equal(old, [2, 0, 0, 0, 0, 0, 0])

    def test_size(self):
        m = pair(True)
        size = Size(m)
        old = Space(m, [1, 2])
        new = Space(m, [2, 3])
        for s in (old, new):
            self.assertEqual(size(s.levels), s.nfree)
        self.assertTrue(inclusion(old, new)["clamp_preserved"])
        with self.assertRaises(ValueError):
            plan(m, old.levels)

    def test_turn(self):
        # Exact right circular quarter cylinder. Outward normal sweeps a right angle.
        x = np.array([[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
        net = np.ones((3, 2, 2, 4))
        net[..., :2] = x[:, None, None, :]
        net[:, 0, :, :2] *= 0.5
        net[:, :, 0, 2] = 0.0
        net[1] *= np.sqrt(0.5)
        for m in (1, 4):
            y = net.copy()
            y[..., :3] = np.roll(m * y[..., :3], 1, axis=-1) + y[..., 3:] * [
                12.0,
                4.0,
                -9.0,
            ]
            self.assertAlmostEqual(turning(y, (1, 1)), np.pi / 2)
            self.assertAlmostEqual(turning(y, (2, 0)), 0.0)
        self.assertAlmostEqual(turning(net.swapaxes(1, 2)[:, ::-1], (2, 1)), np.pi / 2)


if __name__ == "__main__":
    unittest.main()
