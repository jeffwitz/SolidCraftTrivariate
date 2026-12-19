"""Independent analytical box and seam controls for a disposable screen."""

import unittest
import numpy as np
import voxel


def box(dim):
    src = np.full(tuple(np.array(dim) + 7), -1, np.int32)
    q = src[3:-3, 3:-3, 3:-3]
    for i in range(3):
        q.swapaxes(i, 0)[0] = 2 * i
        q.swapaxes(i, 0)[-1] = 2 * i + 1
    return src


class Screen(unittest.TestCase):
    def test_cube(self):
        a = box([22] * 3)
        inside, ids = voxel.transform(a)
        p = np.argwhere(inside)
        feet = np.stack(np.unravel_index(ids[inside], a.shape), 1)
        self.assertEqual(len(p), 21**3)
        expected = np.minimum(p - 3, 25 - p).min(1)
        np.testing.assert_array_equal(voxel.norm(p - feet), expected)
        x, f, r = voxel.sheets(inside, ids, a, np.arange(6))
        seam = voxel.seams(x, f, r)
        self.assertTrue(seam.any())
        # Cube triple loci follow the body diagonals, not the face centres.
        self.assertLessEqual(np.ptp(abs(x[seam] - 14), axis=1).max(), 3)

    def test_plate(self):
        a = box([26, 26, 9])
        inside, ids = voxel.transform(a)
        p, f, r = voxel.sheets(inside, ids, a, np.arange(6))
        middle = np.all(abs(p[:, :2] - 16) < 4, axis=1)
        self.assertEqual(middle.sum(), 49)
        np.testing.assert_array_equal(p[middle, 2], 7.5)
        self.assertFalse(voxel.ends(p, f, r)[middle].any())
        self.assertFalse(voxel.seams(p, f, r)[middle].any())

    def test_false_seam(self):
        a = box([28, 28, 12])
        a[:17, :, :][a[:17, :, :] == 4] = 6
        p, _, r = voxel.sheets(*voxel.transform(a), a, np.arange(7))
        self.assertTrue(len(p) > 0)
        self.assertFalse((np.sort(r, axis=1) == [4, 6]).all(1).any())

    def test_leak(self):
        a = box([10] * 3)
        a[3, 7, 7] = -1
        with self.assertRaises(ValueError):
            voxel.transform(a)

    def test_termination(self):
        p = np.indices((15, 15, 1)).reshape(3, -1).T.astype(float)
        f = p[:, None, :] + np.array([[0, 0, -6], [0, 0, 6]])
        end = voxel.ends(p, f, np.tile([0, 1], (len(p), 1)))
        self.assertTrue(end[7])
        self.assertFalse(end[len(p) // 2])
