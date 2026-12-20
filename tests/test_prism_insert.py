"""Local right triangles on the material side, not cutaway wedges."""

from copy import deepcopy
from importlib.util import find_spec
import json
from math import comb, pi
import sys
import unittest
import numpy as np
import test_local_rim as g
import test_rim_field as field

sys.path.insert(0, str(g.geo.ROOT))
sys.path.insert(0, str(g.geo.ROOT / "scripts/experiments/recipe_hex"))
if find_spec("gmpy2"):
    from prism_insert import Q, insert, triangle
    from prism_check import Mixed, prism_basis, solve


def patch(s):
    a = np.array([[1.0, -2.0, 3.0], [0.0, 0.0, 4.0], [-1.0, 5.0, -1.0]])
    u = np.zeros((s.size, 3))
    for h, ids in zip(s.nets, s.ids, strict=True):
        u[ids.ravel()] = (h[:, :3] / h[:, 3:]) @ a.T + [1.0, 2.0, 3.0]
    sites = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 0.0],
            [0.47, 0.53, 0.39],
            [0.1, 0.3, 0.2],
        ]
    )
    for k, ids in enumerate(s.ids):
        x, v, grad, j = s.evaluate(k, sites)
        coef = u[ids.ravel()]
        np.testing.assert_allclose(
            v @ coef, x @ a.T + [1.0, 2.0, 3.0], rtol=0, atol=2.0e-11
        )
        np.testing.assert_allclose(
            coef.T @ grad, np.broadcast_to(a, (len(x), 3, 3)), rtol=0, atol=1.0e-10
        )
        assert np.all(np.linalg.det(j) > 0)


def net_volume(h, x, w):
    j = g.geo.ref.jacobian(h.astype(float), x)
    return np.einsum("ijk,i,j,k", np.linalg.det(j), w, w, w)


def loss(body, s):
    # Integrate only the replacement and its precursor. No subtraction
    # of two whole bodies. Compare to the analytical revolution below.
    x, w = np.polynomial.legendre.leggauss(12)
    x = (1 + x) / 2
    w = w / 2
    u, v, t = np.stack(np.meshgrid(x, x, x, indexing="ij")).reshape(3, -1)
    weights = np.einsum("i,j,k->ijk", w, w, w).ravel() * (1 - v)
    tab = prism_basis(4, np.column_stack([u * (1 - v), v, t]))
    total = 0
    for p in body["parents"]:
        if p["id"] not in s:
            continue
        a = s[p["id"]]
        total += net_volume(g.cube(p)[:, :, -3:], x, w)
        total -= net_volume(a.lower, x, w) + net_volume(a.outer, x, w)
        h = tab @ np.array(list(a.wedge.values()), float).reshape(-1, 4)
        point = h[0, :, :3] / h[0, :, 3:]
        j = (h[1:, :, :3] - point * h[1:, :, 3:]) / h[0, :, 3:]
        total -= weights @ np.linalg.det(j.transpose(1, 2, 0))
    return total


def moved(s, t):
    assert s.keys() == t.keys()
    for key, a in s.items():
        b = t[key]
        for p, q in [
            (a.lower, b.lower),
            (a.outer, b.outer),
            *zip(a.wedge.values(), b.wedge.values(), strict=True),
        ]:
            x, y, z, w = p.reshape(-1, 4).T
            assert np.array_equal(
                q.reshape(-1, 4).T, np.stack([11 * w - 2 * y, 2 * x - 17 * w, 2 * z, w])
            )


@unittest.skipUnless(
    g.EXE.exists() and find_spec("gmpy2"), "build compiled_sweep and install gmpy2"
)
class Insert(unittest.TestCase):
    @unittest.skipUnless(find_spec("sympy"), "symbolic identity oracle needs sympy")
    def test_exact_triangle(self):
        import sympy as sp

        u, v = sp.symbols("u v")
        D = 1 - u**2 * v / 2
        B = 1 + u * v + u**2 * v / 2
        for n in (3, 4, 5):
            for roll in (True, False):
                net = triangle(
                    *np.array([[0, 0, 1], [1, 0, 1], [0, 1, 1]], object), roll, n
                )
                x, y, d = [
                    sp.expand(
                        sum(
                            comb(n, i)
                            * comb(n - i, j)
                            * u**i
                            * v**j
                            * (1 - u - v) ** (n - i - j)
                            * sp.Rational(str(h[axis]))
                            for (i, j), h in net.items()
                        )
                    )
                    for axis in range(3)
                ]
                jac = sp.Matrix([x / d, y / d]).jacobian([u, v])
                self.assertEqual(
                    sp.factor(jac.det()), sp.factor((1 + u) * B / D**3) if roll else 1
                )
                self.assertEqual((x.subs(v, 0), y.subs(v, 0), d.subs(v, 0)), (u, 0, 1))
                self.assertEqual((x.subs(u, 0), y.subs(u, 0), d.subs(u, 0)), (0, v, 1))
                if roll:
                    self.assertEqual(d, D)
                    self.assertEqual(
                        sp.expand((x * x + y * y - d * d).subs(v, 1 - u)), 0
                    )
                else:
                    self.assertEqual((x, y, d), (u, v, 1))

    def test_seeded(self):
        count = 0
        for k, p, r, _ in g.cases():
            if not g.FULL and k not in (0, 1, 8, 35, 42):
                continue
            pair = []
            for recipe, scale in ((p, 1), (g.geo.moved(p), 2)):
                body = g.native(recipe, "compile", "insert")["body"]
                before = deepcopy(body)
                if k in (35, 42):
                    with self.assertRaisesRegex(ValueError, "outer transition"):
                        insert(body, "feature/bore/wall", scale, scale)
                else:
                    s = insert(body, "feature/bore/wall", scale, scale)
                    pair.append(s)
                    if scale == 1:
                        removed = pi * (2 * r * (1 - pi / 4) + 5 / 3 - pi / 2)
                        self.assertAlmostEqual(loss(body, s), removed, places=8)
                self.assertEqual(body, before)
            if pair:
                moved(*pair)
                count += 1
        if g.FULL:
            self.assertGreaterEqual(count, 50)

    def test_sizes(self):
        for name, p, r, _ in g.named():
            for raw, scale in ((p, 1), (g.geo.moved(p), 2)):
                body = g.native(raw, "compile", "insert")["body"]
                for d in (1, 2, 4):
                    q = Q(scale, d)
                    if (name == "deep" and d > 1) or (name == "historical" and d == 4):
                        with self.assertRaisesRegex(ValueError, "transition"):
                            insert(body, "feature/bore/wall", q, q)
                    else:
                        s = insert(body, "feature/bore/wall", q, q)
                        for cell in s.values():
                            for low, h, *_ in [cell.prism_bounds, *cell.hex_bounds]:
                                self.assertGreater(low, 0)
                                self.assertLessEqual(h, 2500)

    def test_field(self):
        for name, p, r, area in list(g.named())[:2]:
            b = g.native(p, "compile", "field")["body"]
            for d, roll in [(1, True), (4, True), (1, False)]:
                sectors = insert(b, "feature/bore/wall", Q(1, d), Q(1, d), roll)
                s = Mixed(b, sectors)
                patch(s)
                self.assertEqual(len(sectors), 8)
                self.assertEqual(s.hexes, 72 if name == "hole" else 84)
                if g.FULL:
                    v, a = g.expected(
                        p, r, area, "fillet" if roll else "chamfer", 1 / d
                    )
                    energies = []
                    for q in (8, 12):
                        z = solve(s, json.loads(field.JOB.read_bytes())["material"], q)
                        print(name, d, roll, q, z, flush=True)
                        field.balance(z, v, a)
                        energies.append(z["strain_energy_n_mm"])
                    np.testing.assert_allclose(*energies, rtol=1.0e-5)

    def test_refusals(self):
        p = next(g.named())[1]
        b = g.native(p, "compile", "refuse")["body"]
        for a, c in [(0, 1), (1, 2), (1, -1), (2, 2), (Q(1, 1000), Q(1, 1000))]:
            with self.assertRaises(ValueError):
                insert(b, "feature/bore/wall", a, c)
        bad = insert(b, "feature/bore/wall", 1, 1)
        next(iter(bad.values())).wedge[1, 0][1, 0] += 1
        with self.assertRaisesRegex(ValueError, "unpaired"):
            Mixed(b, bad)
        e = g.native(g.geo.ref.plate(3, 4, 0, 0), "compile", "ellipse")["body"]
        with self.assertRaises(ValueError):
            insert(e, "feature/bore/wall", 1, 1)
