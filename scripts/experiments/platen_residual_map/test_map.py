"""Independent checks of R4 work, shares and support labels."""

import json
from pathlib import Path
import unittest
import numpy as np
from scipy.interpolate import BSpline
from global_work import Mixed, mixed_op
from probes import ARMS
from maps import rectangle, label


class Map(unittest.TestCase):
    def test_linear(self):
        # For trial x_j, integral(test_,i * trial_,j) is just the face
        # difference of the test integrated over the other two dimensions.
        axes = []
        trial = []
        lines = []
        D = np.array([[1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0]])
        for k in range(3):
            a = BSpline([0, 0, 0, 0.4, 1, 1, 1], np.eye(4), 2)
            b = BSpline([0, 0, 0, 0.2, 0.7, 1, 1, 1], np.eye(5), 2)
            axes.append(Mixed(D[:, 1:3], a, b))
            trial.append(np.array([0, 0.1, 0.45, 0.85, 1]))
            lines.append([a.integrate(0, 1), a(1.0) - a(0.0)])
        p = (
            np.stack(np.meshgrid(*trial, indexing="ij"), axis=-1)
            .transpose(0, 2, 1, 3)
            .reshape(-1, 3)
        )
        for i, j in np.ndindex(3, 3):
            g = mixed_op(axes, D, i, j) @ p
            expected = np.zeros_like(g)
            expected[:, j] = np.einsum(
                "i,j,k->ikj", *(lines[k][k == i] for k in range(3))
            ).ravel()
            np.testing.assert_allclose(g, expected, rtol=0, atol=2e-14)

    def test_labels(self):
        rect = np.array([[2, 6], [1, 8]])
        points = np.array([[2, 1], [4, 5], [-1, -3], [7, 2]])
        np.testing.assert_allclose(rectangle(points, rect), [0, 2, 5, 1])
        self.assertEqual(label(np.array([[3.0, 5.0, 4.0, 8.0]]), 2)[0], 4)

    def test_physical(self):
        for q in "69":
            src = np.load(f"global{q}.npz")
            work = src["work"]
            for i, arm in enumerate(ARMS[1:], 1):
                work[:, :, i] += np.load(f"local-{arm}{q}.npy").reshape(-1, 3)
            for record in json.loads(Path(f"direct{q}.json").read_text()):
                r = record["row"]
                np.testing.assert_allclose(
                    work[r], record["work"], rtol=1e-8, atol=1e-9
                )
                np.testing.assert_allclose(src["energy"][r], record["diag"], rtol=1e-10)

    def test_relaxation(self):
        from restricted import relax
        from target import D

        K = np.array([[4.0, 1.0], [1.0, 2.0]])
        r = np.array([[3.0, 0.0], [1.0, 4.0]])
        reduction, res = relax(K, r)
        # Closed-form inverse and direct evaluation of minimized potential.
        z = -np.array([[2.0, -1.0], [-1.0, 4.0]]) @ r / 7
        np.testing.assert_allclose(
            reduction * abs(D), -np.sum(z * (K @ z + 2 * r), axis=0)
        )
        self.assertLess(res.max(), 1e-12)

    def test_preserve_failure(self):
        result = json.loads(Path("restricted.json").read_text())
        row = json.loads(Path("q6-failure.json").read_text())
        self.assertGreater(result["6"]["diag_error"], 1e-5)
        self.assertFalse(result["checks"] or result["half_gate"])
        self.assertAlmostEqual(row["cosine"], row["native"], places=9)
        self.assertLess(abs(row["linear_gauss"] / row["restricted"] - 1), 1e-5)

    def test_readback(self):
        stats = json.loads(Path("metrics.json").read_text())
        d = np.load("maps.npz")
        for arm in ARMS:
            u, v = (d[arm + q] for q in "69")
            for q, a in zip("69", (u, v)):
                self.assertTrue(np.all(a >= 0))
                self.assertTrue(np.all(a[:, :, 0] == 0))
                m = stats["metrics"][arm + q]
                self.assertAlmostEqual(a.sum(), m["total"])
                for r in "123":
                    self.assertAlmostEqual(sum(o["share"] for o in m[r].values()), 1)
            self.assertAlmostEqual(
                np.linalg.norm((u / u.sum() - v / v.sum()).ravel(), 1),
                stats["gates"][arm]["L1"],
            )


if __name__ == "__main__":
    unittest.main()
