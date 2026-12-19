"""Independent checks of the frozen native replay. Run in the audited workspace."""

from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from bands import Band
from chart_check import patches, check
from material_intervals import REF
from native_domain import setup, replay, Traces, integration
from readback import vm
from wall_cut import cut_rule


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, _, cls.t, cls.stage = setup()

    def test_domain_without_interpolator(self):
        # Fail even if the old surrogate happens to give a similar total volume.
        with patch(
            "material_intervals.CubicSpline",
            side_effect=AssertionError("interpolated wall"),
        ):
            D, L, info = integration(self.t, self.stage[0], 9)
        self.assertTrue(np.all(D[:, 0] > 0) and np.all(L[:, 0] > 0))
        self.assertAlmostEqual(info["volume"], 166926.19429554508, places=4)
        self.assertAlmostEqual(info["removed"], 2.7959226418752223, places=7)

    def test_refusals(self):
        body = replay()
        for role in ["cap_chamfer", "cap_fillet"]:
            bad = deepcopy(body)
            face = next(
                f for f in bad["boundary_regions"] if f["lineage"]["role"] == role
            )
            face["region"]["domain"][1][0] = [0, 1]
            with self.assertRaisesRegex(ValueError, "terminal"):
                Traces(self.d, bad)
        bad = deepcopy(body)
        bad["boundary_regions"].remove(
            next(
                f
                for f in bad["boundary_regions"]
                if f["lineage"]["role"] == "cap_chamfer"
            )
        )
        with self.assertRaisesRegex(ValueError, "inconsistent wall"):
            Traces(self.d, bad)
        self.assertEqual(body, replay())

    def test_charts(self):
        rng = np.random.default_rng(59)
        for k in (False, True):
            b = Band(self.d, k)
            P, scale = patches(b)
            # Independently compare every recovered patch to direct SciPy evaluation.
            ab = np.array(list(np.ndindex(P.shape[:2])))
            t = rng.random(ab.shape)
            t[0, 1] = 0
            uv = []
            for i, s in enumerate([b.u, b.r]):
                edges = np.unique(s.t)
                if i:
                    edges[0] = -1 / 1024
                uv.append(edges[ab[:, i]] + t[:, i] * np.diff(edges)[ab[:, i]])

            def weights(t):
                return np.array(
                    [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3]
                ).T

            exact = np.einsum(
                "pi,pj,pijc->pc",
                *(weights(ti) for ti in t.T),
                np.array(P / scale, float).reshape(-1, 4, 4, 2),
            )
            b.r.extrapolate = True
            np.testing.assert_allclose(
                exact, b.plane(*uv, geom=True)[0], rtol=0, atol=1e-12
            )
            b.net[:, 0] *= -1
            with self.assertRaisesRegex(ValueError, "orientation"):
                check(b, self.d, self.t)

    def test_cut(self):
        for k in (False, True):
            b = Band(self.d, k)
            uv, w = cut_rule(b, 6, self.t)
            self.assertTrue((w > 0).all() and (uv[:, 1] >= -1 / 1024).all())

    def test_archive(self):
        ref = vm(np.load(REF.parent / "dirichlet-crossing/stresses.npz")["Uref"])
        xyz = np.load(REF / "stresses.npz")["xyz"]
        m = json.loads(Path("metrics.json").read_text())
        data = np.load("stresses.npz")
        self.assertEqual(
            set(data.files), {a + "Yq" + q for a in ("bulk", "offset") for q in "69"}
        )
        for tag, S in data.items():
            field = vm(S)
            sol = m["solves"][tag]
            for (i, j), score in zip(np.ndindex(2, 2), sol["profiles"], strict=True):
                a, b = field[i, j], ref[i, j]
                p = xyz[i, j]
                vals = (
                    np.linalg.norm(a - b) / np.linalg.norm(b),
                    abs(a.max() / b.max() - 1),
                    np.linalg.norm(p[a.argmax()] - p[b.argmax()]),
                )
                np.testing.assert_allclose(
                    vals,
                    [score[k] for k in ("vm", "error", "motion")],
                    rtol=0,
                    atol=1e-11,
                )


if __name__ == "__main__":
    unittest.main()
