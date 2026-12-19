"""Independent numerical and regression checks on the archived experiment."""

import json
from pathlib import Path
import unittest
import numpy as np
import scipy.sparse as sp
from material_intervals import ROOT, REF, inputs, domain
from forms import pairs, top_integrals
from solve import upper_trace
from ladder import ladder, insert
from depth import tests as candidates


class TestLadder(unittest.TestCase):
    def test_trace(self):
        data = json.loads(
            (ROOT / "tests/regressions/offset_thb_platen.json").read_text()
        )
        d, _ = inputs()
        s, E, c, *_ = ladder(d)[-1]
        expected = upper_trace(d, s, E)
        self.assertEqual(expected.sum(), data["active"])
        self.assertEqual(
            (c[:, 1] == d.box[2, 1]).sum() * len(s[1].c) - expected.sum(),
            data["disjoint"],
        )
        for q in (6, 9):
            _, L, info = domain(d, s, q)
            f = top_integrals(s, E, L)
            np.testing.assert_array_equal(f > 0, expected)
            np.testing.assert_array_equal(f[~expected], 0.0)
            self.assertAlmostEqual(f.sum(), info["area"], places=9)
            for row in data["examples"]:
                self.assertEqual(f[row["row"]], 0.0)

    def test_depth_platen(self):
        from depth import stage

        info = json.loads(Path("metrics.json").read_text())
        d, _ = inputs()
        s, E, c, *_ = stage(d, info["marks"]["knots"])
        top = upper_trace(d, s, E)
        self.assertEqual(top.sum(), 838)
        for q in (6, 9):
            v = info["solves"][f"offsetYq{q}"]
            self.assertEqual(v["screened_upper"], 3)
            self.assertEqual(v["prescribed"], top.sum())
            _, L, _ = domain(d, s, q)
            f = top_integrals(s, E, L)
            np.testing.assert_array_equal(f > 0, top)
            # Directly sample the complete clamped normal trace on flat material.
            Y = s[1]
            mask = top.reshape(len(c), len(Y.c))
            cap = (E @ mask.reshape(len(c), -1)).reshape(len(s[0].c), len(s[2].c), -1)[
                :, -1, :
            ]
            t = np.linspace(0.05, 0.95, 17)
            for block in np.array_split(L, 20):
                lo, hi = block[:, 3, None], block[:, 4, None]
                y = lo * (1 - t) + hi * t
                trace = np.einsum("pi,pki->pk", s[0](block[:, 1]) @ cap, Y(y))
                np.testing.assert_allclose(trace, 1, rtol=0, atol=2e-13)

    def test_nested_jets(self):
        d, _ = inputs()
        rng = np.random.default_rng(42)
        p = rng.uniform(*d.box[::2].T, (250, 2))
        before = None
        for (x, y, z), E, c, P, _ in ladder(d):
            if before is None:
                coef = rng.normal(size=E.shape[1])
            else:
                coef = P @ coef
            vals = []
            for a, b in [(0, 0), (1, 0), (0, 1)]:
                X, Z = x(p[:, 0], a), z(p[:, 1], b)
                direct = np.einsum(
                    "pi,ij,pj->p", X, (E @ coef).reshape(len(x.c), -1), Z
                )
                raw = pairs(sp.csr_matrix(X), sp.csr_matrix(Z)) @ E @ coef
                np.testing.assert_allclose(raw, direct, atol=2e-13, rtol=0)
                vals.append(raw)
            if before is not None:
                np.testing.assert_allclose(vals, before, atol=2e-13, rtol=0)
            before = vals

    def test_details(self):
        d, _ = inputs()
        (_, y, _), *_ = ladder(d)[1]
        t = np.unique(y.t)
        selected = np.unique(np.r_[(t[1:] + t[:-1]) / 2, d.depth])
        Y, P = insert(y, selected)
        modes = np.column_stack(list(candidates(y, selected)))
        self.assertEqual(
            np.linalg.matrix_rank(np.column_stack((P.toarray(), modes))), len(Y.c)
        )

    def test_scores(self):
        def vm(z):
            e = np.linalg.eigvalsh(z)
            return np.linalg.norm(e - np.roll(e, 1, axis=-1), axis=-1) / np.sqrt(2)

        truth = vm(np.load(REF.parent / "dirichlet-crossing/stresses.npz")["Uref"])
        x = np.load(REF / "stresses.npz")["xyz"]
        records = json.loads(Path("metrics.json").read_text())["solves"]
        tensors = np.load("stresses.npz")
        self.assertEqual(len(tensors.files), 16)
        for tag, z in tensors.items():
            v = vm(z)
            for (i, k), line in zip(
                np.ndindex(2, 2), records[tag]["profiles"], strict=True
            ):
                ref, u = truth[i, k], v[i, k]
                err = np.sqrt(np.sum((ref - u) ** 2) / np.sum(ref**2))
                amp = abs(u.max() / ref.max() - 1)
                p = x[i, k]
                dist = np.linalg.norm(p[u.argmax()] - p[ref.argmax()])
                same = (p[u.argmax(), 0] < 10) == (p[ref.argmax(), 0] < 10)
                np.testing.assert_allclose(
                    [err, amp, dist],
                    [line[a] for a in ("vm", "error", "motion")],
                    rtol=0,
                    atol=1e-11,
                )
                self.assertEqual(
                    line["passed"],
                    bool(
                        err <= 0.05 and amp <= 0.05 and (k or (same and dist <= 0.75))
                    ),
                )


if __name__ == "__main__":
    unittest.main()
