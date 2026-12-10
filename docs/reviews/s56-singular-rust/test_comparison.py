"""Small independent sanity checks for coefficient and stiffness comparisons."""

import unittest
from types import SimpleNamespace
import numpy as np
from compare import B2L, basis_change


class CoefficientTransfer(unittest.TestCase):
    def test_permutation_and_work(self):
        domain = ((0.0, 1.0),) * 3
        cell = SimpleNamespace(parent="prism", bounds=domain, id="prism:0")
        rng = np.random.default_rng(411)
        ids = rng.permutation(27)
        bern = np.arange(81.0).reshape(27, 3)
        samples = dict(
            native_parent_id=cell.parent,
            domain=domain,
            scalar_dofs=ids,
            u_mm=(B2L @ bern).tolist(),
        )
        result = dict(scalar_dofs=27, sampled_cells=[samples])
        P, u = basis_change([cell], result, {cell.id: np.arange(27).reshape(3, 3, 3)})
        np.testing.assert_array_equal(P @ bern, u)
        A = rng.normal(size=(27, 27))
        K = A.T @ A
        for x, y in zip(bern.T, u.T):
            self.assertAlmostEqual(x @ (P.T @ (K @ (P @ x))), y @ K @ y, places=7)

    def test_duplicate_cell_refused(self):
        c = SimpleNamespace(parent="prism", bounds=((0, 1),) * 3, id="prism:0")
        sample = dict(
            native_parent_id=c.parent,
            domain=c.bounds,
            scalar_dofs=list(range(27)),
            u_mm=np.zeros((27, 3)),
        )
        with self.assertRaisesRegex(ValueError, "duplicate Rust cell"):
            basis_change(
                [c],
                dict(scalar_dofs=27, sampled_cells=[sample, sample]),
                {c.id: np.arange(27)},
            )


if __name__ == "__main__":
    unittest.main()
