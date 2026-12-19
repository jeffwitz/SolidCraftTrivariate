"""Independent curved-section check and defects. No crossing or FEM input."""

import unittest
import numpy as np
from wall_space import hierarchy, section, seam_check


class Section(unittest.TestCase):
    def test_curved(self):
        # Curved material strip (X,Z)=(u,v+u²), det=1. The target and
        # gradient are evaluated analytically, not from discrete jets.
        sel = [np.flatnonzero(np.indices((n, n))[1] >= n // 2) for n in (4, 8)]
        _, spaces, _ = hierarchy(4, 1, sel, 2)
        errors = []
        for lev, (_, T) in enumerate(spaces):
            n = 4 * 2**lev
            seam_check(T, n)

            def samples(m):
                x, w = np.polynomial.legendre.leggauss(m)
                t = ((np.arange(16)[:, None] + (1 + x) / 2) / 16).ravel()
                u, v = np.meshgrid(t, t, indexing="ij")
                u = u.ravel()
                v = v.ravel()
                wt = np.outer(np.tile(w, 16), np.tile(w, 16)).ravel() / 32**2
                g = np.sin(np.pi * u) ** 2
                h = v * v * np.exp(v)
                exact = np.array(
                    [
                        g * h,
                        np.pi * np.sin(2 * np.pi * u) * h,
                        g * v * (v + 2) * np.exp(v),
                    ]
                ).T
                ids, A = section(T, n, np.column_stack((u, v)))
                self.assertEqual(len(ids), T.shape[1])
                exact[:, 1] -= 2 * u * exact[:, 2]
                A[:, 1] -= 2 * u[:, None] * A[:, 2]
                return (A * np.sqrt(wt)[:, None, None]).reshape(-1, len(ids)), (
                    exact * np.sqrt(wt)[:, None]
                ).ravel()

            M, b = samples(4)
            coef = np.linalg.solve(M.T @ M, M.T @ b)
            M, b = samples(5)
            errors.append(float(np.linalg.norm(M @ coef - b) / np.linalg.norm(b)))
        print("independent section H1 errors", errors)
        self.assertTrue(np.all(np.diff(errors) < 0))

    def test_orphan(self):
        with self.assertRaisesRegex(ValueError, "ancestor"):
            hierarchy(4, 0, [[0], [63]], 2)

    def test_empty(self):
        _, levels, ops = hierarchy(4, 0, [[], []], 2)
        for op in ops:
            np.testing.assert_array_equal(op.toarray(), np.eye(8))


if __name__ == "__main__":
    unittest.main()
