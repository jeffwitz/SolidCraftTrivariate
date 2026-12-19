"""Independent plane offsets and a uniaxial elastic patch on actual layered spans."""

import unittest
from copy import deepcopy
import numpy as np
import affine_space as af
from offset_layers import build
from crossing import conditions, assemble
from scipy.sparse.linalg import spsolve


def slab(a, b, h, slope=0.0, bend=0.0, count=1):
    x, y, z = np.indices((4, 4, 4)).reshape(3, -1) / 3
    cells = []
    walls = {}
    for i in range(count):
        u = a * (i + x)
        xyz = np.column_stack(
            [u, b * y, h * z + slope * u + bend * y * (1 - y) * (1 - z)]
        )
        cells.append(
            dict(
                field_xyz=xyz.tolist(),
                field_weights=[1.0] * 64,
                field_degrees=[3] * 3,
                rails=[],
            )
        )
        walls[i, 2, 0] = "lower"
        walls[i, 2, 1] = "upper"
    pairs = [((i, 0, 1), (i + 1, 0, 0), {}, True) for i in range(count - 1)]
    return cells, pairs, walls


def face(c, side):
    return np.array(c["field_xyz"]).reshape(4, 4, 4, 3)[:, :, side]


class Layers(unittest.TestCase):
    def test_seeded_planes(self):
        rng = np.random.default_rng(945)
        for _ in range(50):
            a, b, h = rng.uniform(1, 6, 3)
            slope = rng.uniform(-0.7, 0.7)
            pitch = h * rng.uniform(0.02, 0.18)
            src, pairs, walls = slab(a, b, h, slope, count=2)
            old = deepcopy(src)
            result = build(src, pairs, walls, pitch)
            self.assertEqual(old, src)
            spans, P, ctrl, children, _, _, info = result
            self.assertEqual(info["new_c1"], 4)
            self.assertEqual(np.linalg.matrix_rank(P.toarray()), len(ctrl))
            for i, ids in children.items():
                lo, mid, hi = [spans[j] for j in ids]
                np.testing.assert_allclose(face(lo, 0), face(src[i], 0), atol=1e-12)
                np.testing.assert_allclose(face(hi, -1), face(src[i], -1), atol=1e-12)
                for side, target in [(0, 0.0), (-1, h)]:
                    q = face(mid, side)
                    d = abs(q[:, :, 2] - q[:, :, 0] * slope - target) / np.hypot(
                        1, slope
                    )
                    np.testing.assert_allclose(d, pitch, atol=1e-12)
            scale = rng.uniform(0.3, 5)
            shift = rng.normal(size=3)

            def transform(x):
                return scale * np.roll(x, 1, axis=1) + shift

            for c in src:
                c["field_xyz"] = transform(c["field_xyz"]).tolist()
            other = build(src, pairs, walls, pitch * scale)
            self.assertEqual(other[-1], info)
            np.testing.assert_allclose(other[2], transform(ctrl), atol=1e-10)

    def test_curved_hanging_side(self):
        src, pairs, walls = slab(3, 2, 5, bend=0.4, count=2)
        walls[1, 2, 1] = "lower"
        spans, P, ctrl, children, layout, _, info = build(src, pairs, walls, 0.3)
        self.assertEqual(layout, {0: 2})
        self.assertEqual(info["live_lines"], 12)
        np.testing.assert_allclose(
            spans[-1]["field_xyz"], src[-1]["field_xyz"], atol=1e-12
        )
        # Arbitrary scalar extraction coefficients must agree at the hanging face.
        values = P @ np.random.default_rng(123).normal(size=len(ctrl))
        x = af.grid(np.linspace(0, 1, 5), np.linspace(0, 1, 7))
        for r, i in enumerate(children[0]):
            t = np.insert(x, 0, 1.0, axis=1)
            N, _, J = af.basis(spans[i], t)
            self.assertGreater(np.linalg.det(J).min(), 0)
            t[:, 0] = 0
            t[:, 2] = (r + t[:, 2]) / 3
            R = af.basis(spans[-1], t)[0]
            np.testing.assert_allclose(
                N @ values[spans[i]["scalar_dofs"]],
                R @ values[spans[-1]["scalar_dofs"]],
                atol=1e-11,
            )

    def test_tension_patch(self):
        src, pairs, walls = slab(2, 3, 4, count=2)
        result = build(src, pairs, walls, 0.55)
        job = dict(
            order=6,
            supports=[dict(select=dict(feature="lower"), components=[0, 1, 2])],
            loads=[dict(select=dict(feature="upper"), vector_mpa=[0, 0, 1])],
        )
        M, F = conditions(walls, job, result)
        K, volume = assemble(result[0], M, dict(young_mpa=100, poisson=0), 7)
        u = M @ spsolve(K, (M.T @ F).ravel()).reshape(-1, 3)
        xyz = np.vstack([c["field_xyz"] for c in result[0]])
        self.assertAlmostEqual(volume, 48.0)
        np.testing.assert_allclose(u, xyz * [0, 0, 0.01], atol=1e-11)

    def test_refusals(self):
        src, pairs, walls = slab(1, 2, 3, count=2)
        for case in range(6):
            cells, p, w = deepcopy((src, pairs, walls))
            if case == 0:
                p += p
            if case == 1:
                cells[0]["field_weights"][0] = -1
            if case == 2:
                w = dict.fromkeys(w, "same")
            if case == 3:
                cells[1]["field_xyz"][0][0] += 0.01
            if case == 4:
                cells[1]["field_weights"][0] = 2.0
            before = deepcopy(cells)
            with self.assertRaises(ValueError):
                build(cells, p, w, 0 if case == 5 else 0.1)
            self.assertEqual(before, cells)


if __name__ == "__main__":
    unittest.main()
