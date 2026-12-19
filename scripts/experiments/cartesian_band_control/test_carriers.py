"""Independent derivative, support and archived FEM checks for the matched trial."""

import json
from pathlib import Path
import unittest
import numpy as np
from bands import Band
from carriers import Cartesian, Lattice
from band_verdict import verdict
from material_intervals import REF, inputs


class Control(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        d, _ = inputs()
        cls.pairs = [(Band(d, k), Cartesian(d, k)) for k in (False, True)]

    def test_derivatives_and_seams(self):
        rng = np.random.default_rng(42)
        for band, cart in self.pairs:
            u = rng.uniform(0.002, 0.998, 300)
            r = rng.uniform(0.002, 0.498, 300)
            p, _, (v, dx, dz) = cart.plane(u, r)
            ref, j = band.plane(u, r, geom=True)
            np.testing.assert_array_equal(p, ref)
            self.assertEqual(v.shape[1], 120)
            self.assertGreaterEqual(v.min(), 0)
            for i, dt in enumerate(((1e-6, 0), (0, 1e-6))):

                def sample(sign):
                    return cart.plane(u + sign * dt[0], r + sign * dt[1])[2][0]

                numerical = (sample(1) - sample(-1)) / 2e-6
                analytical = dx * j[:, i, 0, None] + dz * j[:, i, 1, None]
                np.testing.assert_allclose(analytical, numerical, rtol=2e-6, atol=2e-7)
            for a, b in [(u, np.full_like(r, cart.end))] + [
                (np.full_like(u, c), r) for c in (0, 0.5, 1)
            ]:
                np.testing.assert_allclose(cart.plane(a, b)[2], 0, rtol=0, atol=1e-12)

    def test_full_lattice(self):
        # Independent centred cubic formula, sum over all translates in the box.
        rng = np.random.default_rng(13)
        for _, b in self.pairs:
            for i, grid in enumerate(b.halves):
                p = b.plane(
                    (i + rng.random(64)) / 2, rng.random(64) * b.end, geom=True
                )[0]
                nodes = np.indices(grid.owner.shape).reshape(2, -1).T + grid.lo
                dist = ((nodes[:, None] - grid.centres) ** 2).sum(axis=2)
                t = abs(p[:, None, :] / grid.pitch - nodes)
                val = (
                    (np.maximum(2 - t, 0) ** 3 - 4 * np.maximum(1 - t, 0) ** 3) / 6
                ).prod(axis=2)
                direct = val @ np.eye(60)[dist.argmin(axis=1)]
                np.testing.assert_allclose(
                    grid.evaluate(p)[0], direct, rtol=0, atol=1e-14
                )

    def test_no_silent_budget_reduction(self):
        with self.assertRaisesRegex(ValueError, "not enough centres"):
            Lattice(np.zeros((1, 2)), np.ones(1), 60, np.zeros((2, 2)))

    def test_veto(self):
        checks = {"offsetY": {"passed": True}, "cartY": {"passed": True}}
        scores = {
            f"{a}q{q}": dict(profiles=[dict(vm=i)] * 4, reaction_error=2 - i)
            for i, a in enumerate(checks)
            for q in (6, 9)
        }
        self.assertEqual(
            verdict(scores, checks)["offsetY"], dict(local=True, joint=False)
        )
        checks["cartY"]["passed"] = False
        self.assertFalse(verdict(scores, checks)["offsetY"]["local"])
        checks["cartY"]["passed"] = True
        scores["offsetYq9"]["profiles"][2]["vm"] = 1
        self.assertFalse(verdict(scores, checks)["offsetY"]["local"])

    def test_archive(self):
        def vm(z):
            e = np.linalg.eigvalsh(z)
            return np.linalg.norm(e - np.roll(e, 1, axis=-1), axis=-1) / np.sqrt(2)

        ref = np.load(REF.parent / "dirichlet-crossing/stresses.npz")["Uref"]
        xyz = np.load(REF / "stresses.npz")["xyz"]
        data = json.loads(Path("comparison.json").read_text())
        tensors = {
            **np.load(REF.parent / "native-offset-thb/stresses.npz"),
            **np.load("cartesian.npz"),
        }
        self.assertEqual(len(tensors), 6)
        self.assertEqual(data["wins"], verdict(data["solves"], data["checks"]))
        for order in ("6", "9"):
            bands = data["coupling"][order]["bands"]
            self.assertEqual([b["scalar"] for b in bands], [720, 1560])
            self.assertTrue(
                all(b["minimum"] > 1e-10 and b["envelope"] < 1e-9 for b in bands)
            )
        for arm in ("cartY", "bulkY", "offsetY"):
            tags = [arm + "q6", arm + "q9"]
            lo, hi = (vm(tensors[t]) for t in tags)
            delta = np.linalg.norm(lo - hi, axis=-1) / np.linalg.norm(hi, axis=-1)
            energies = [data["solves"][t]["energy"] for t in tags]
            sensitivity = data["checks"][arm]["sensitivity"]
            np.testing.assert_allclose(
                delta.ravel(), sensitivity["profiles"], rtol=0, atol=1e-11
            )
            self.assertEqual(
                sensitivity["passed"],
                bool(delta.max() < 0.02 and abs(energies[0] / energies[1] - 1) < 0.002),
            )
        for tag, S in tensors.items():
            sol = data["solves"][tag]
            self.assertEqual(sol["free"], 81467 if tag.startswith("bulk") else 88307)
            for ij, line in zip(np.ndindex(2, 2), sol["profiles"], strict=True):
                a, b = vm(S[ij]), vm(ref[ij])
                p = xyz[ij]
                values = [
                    np.linalg.norm(a - b) / np.linalg.norm(b),
                    np.linalg.norm(S[ij] - ref[ij]) / np.linalg.norm(ref[ij]),
                    abs(a.max() / b.max() - 1),
                    np.linalg.norm(p[a.argmax()] - p[b.argmax()]),
                ]
                np.testing.assert_allclose(
                    values,
                    [line[k] for k in ("vm", "tensor", "error", "motion")],
                    rtol=0,
                    atol=1e-11,
                )


if __name__ == "__main__":
    unittest.main()
