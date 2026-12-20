import unittest
import numpy as np
from crossing import Block
from space import Mesh, Space
from maps import Field, affine_control, constitutive
from elastic import assemble, components, apply, solve


def pair(curve, scale=1.0):
    # Right element swaps its transverse axes and reverses one. Nonconstant
    # homogeneous gauge produces a genuinely rational shared boundary.
    out = []
    for i in [0, 1]:
        p = np.moveaxis(np.indices((3, 3, 3)), 0, -1).astype(float) * 0.5
        p[..., 0] += i
        w = np.ones((3, 3, 3, 1))
        if curve:
            w[:, 1] *= 1.5
            p[:, 1, 1, 2] += 0.06
            p[1:, 1, 1, 0] += 0.09
            p[0, 1, 1, 0] += 0.09 * i
        h = np.concatenate((scale * p * w, w), axis=3)
        if i:
            h = h.swapaxes(1, 2)[:, :, ::-1]
        tags = {
            (a, b): "other" for a in range(3) for b in range(2) if (a, b) != (0, 1 - i)
        }
        for k in [0, 1]:
            tags[1 if i else 2, k] = ["base", "top"][k]
        out.append(Block((i,), h, tags))
    return Mesh(out)


class Test(unittest.TestCase):
    def test_patch(self):
        rng = np.random.default_rng(349)
        for curved in [False, True]:
            mesh = pair(curved)
            for levels in [[0, 0], [1, 0], [1, 2]]:
                s = Space(mesh, levels)
                x = affine_control(s)
                a = rng.normal(size=(3, 3))
                field = Field(s, x @ a.T + 2)
                for e in range(2):
                    _, _, _, g = field.evaluate(e, rng.random((8, 3)))
                    self.assertLess(np.max(abs(g - a)), 1e-10)
                k, f, r = assemble(s, 4)
                upper = components(k, s).toarray()
                z = rng.normal(size=x.shape)
                z[~s.free] = 0
                b = upper + np.triu(upper, 1).T
                np.testing.assert_allclose(
                    (b @ z[s.free].ravel()).reshape(-1, 3),
                    apply(k, z)[s.free],
                    atol=1e-8,
                )
                omega = a - a.T
                self.assertLess(np.linalg.norm(apply(k, x @ omega + 1)), 1e-7)
                self.assertLess(r["affine_max"], 1e-10)
                if not curved:
                    sig = constitutive(a)
                    self.assertAlmostEqual(
                        np.vdot(x @ a.T, apply(k, x @ a.T)),
                        2 * np.vdot(a, sig),
                        places=7,
                    )
                    self.assertAlmostEqual(f[:, 2].sum(), -2.0)

    def test_solve(self):
        for m in (1.0, 3.0):
            s = Space(pair(True, m), [0, 1])
            u, r = solve(s, 4)
            self.assertLess(max(r["imbalance"], r["residual"]), 1e-9)
            self.assertGreater(r["energy"], 0.0)
            if m == 1:
                prev = u
            else:
                np.testing.assert_allclose(prev * m, u, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
