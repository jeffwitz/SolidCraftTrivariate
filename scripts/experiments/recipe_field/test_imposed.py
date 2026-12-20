import unittest
import numpy as np
from test_field import pair
from space import Space
from elastic import assemble
from imposed import adapted, prescribed, equilibrate, observe
from maps import affine_control, Field, LAM, MU
from travel import select


class Imposed(unittest.TestCase):
    def test_patch(self):
        for scale in [1.0, 3.0]:
            m = pair(False, scale)
            patch = list(select(m, False))
            s = Space(adapted(m, patch), [0, 1])
            k, f, _ = assemble(s, 4)
            d = -0.002 * scale
            lift, mask = prescribed(s, patch, {2: d})
            # Uniaxial strain: independent analytical reaction on a box with
            # lateral traction lambda * strain. Apply loads by constant stress
            # virtual work on the transverse faces only (no axial force).
            from maps import transforms, interpolant, tabulate

            f *= 0
            for e, net in enumerate(s.mesh.nets):
                n = 2 ** int(s.levels[e])
                for sub, ids, t in transforms(s, e):
                    g, w = tabulate(net, interpolant(net), n, sub, 4, t)
                    f[ids, :2] += (
                        LAM * d / scale * np.einsum("q,qik->ik", w, g[:, :, :2])
                    )
            u, r = equilibrate(k, s, f, lift, mask)
            exact = np.zeros_like(u)
            exact[:, 2] = affine_control(s)[:, 2] * d / scale
            np.testing.assert_allclose(u, exact, atol=1e-13)
            self.assertAlmostEqual(
                r["reaction"][2], (LAM + 2 * MU) * d * 2 * scale, places=8
            )
            self.assertLess(r["work_error"], 1e-11)

    def test_corrected_trace(self):
        rng = np.random.default_rng(954)
        for local in [False, True]:
            m = pair(True)
            patch = list(select(m, local))
            s = Space(adapted(m, patch), [2, 1])
            lift, mask = prescribed(s, patch, {2: -0.001})
            u = rng.normal(size=lift.shape)
            u[mask] = lift[mask]
            self.assertFalse(mask[:, :2].any())
            obs = observe(s, u, patch, -0.001, 5)
            self.assertLess(obs["selected"]["max_about_d"], 1e-13)
            if local:
                self.assertGreater(obs["outside"]["max_about_d"], 1e-3)
            x = affine_control(s)
            for e in range(2):
                g = Field(s, x).evaluate(e, rng.random((8, 3)))[3]
                self.assertLess(np.max(abs(g - np.eye(3))), 1e-11)

    def test_reject(self):
        m = pair(True)
        old = list(m.stencil)
        patch = list(select(m, True))
        for cases in ([], patch * 2, [(0, (2, 0))], [(0, (0, 1))]):
            with self.assertRaises(ValueError):
                adapted(m, cases)
        m.nets[0][1, 1, -1, 2] += 1e-5
        with self.assertRaises(ValueError):
            adapted(m, patch)
        self.assertEqual(old, m.stencil)
