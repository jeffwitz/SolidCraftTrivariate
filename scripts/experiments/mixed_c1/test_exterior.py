"""Independent physical stresses and end-cut checks for the extended patch."""

import unittest
import numpy as np
from test_turn import Transmitted
from turn_elastic import real
from elastic import quadrature
from chart import x


class Axial(Transmitted):
    # u = d H(x) y_+² z_+², H=1 on the core, cubic Hermite ramps on
    # the outer axial strips. Read the lengths from their end planes.
    def __init__(self, m, E, nu):
        super().__init__(m, m.inner.turn, m.inner.alpha, E, nu)
        tips = [
            -real(f.get((0, 0, 0), 0))
            for _, f, _ in m.ring.ends
            if f is not None and f.diff(x)
        ]
        self.edges = [(self.left, min(tips)), (1, max(tips))]
        if not min(tips) < self.left < 1 < max(tips):
            raise ValueError("incomplete axial strips")

    def derivatives(self, X):
        u, v, w = ((X - self.o) @ self.B).T
        a = np.ones_like(u)
        da = np.zeros_like(u)
        dda = np.zeros_like(u)
        for start, end in self.edges:
            h = end - start
            r = (u - start) / h
            mask = r > 0
            a[mask] = 1 - 3 * r[mask] ** 2 + 2 * r[mask] ** 3
            da[mask] = 6 * r[mask] * (r[mask] - 1) / h
            dda[mask] = 6 * (2 * r[mask] - 1) / h**2
        v = np.maximum(v, 0)
        w = np.maximum(w, 0)
        b = v * v * w * w
        db = 2 * v * w * w
        c = 2 * v * v * w
        grad = np.stack([da * b, a * db, a * c], axis=-1)
        H = np.array(
            [
                [dda * b, da * db, da * c],
                [da * db, 2 * a * w * w * (v > 0), 4 * a * v * w],
                [da * c, 4 * a * v * w, 2 * a * v * v * (w > 0)],
            ]
        )
        return grad @ self.B.T, self.B @ H.transpose(2, 0, 1) @ self.B.T


def patch(m, E, nu, n):
    loads = Axial(m, E, nu)
    sol = m.solve(n, E, nu, loads, residual_limit=1e-8)
    errors = []

    def read(key, pts):
        X, u, g = sol.sample((key, "hex"), pts)
        eps = (g + g.swapaxes(1, 2)) / 2
        sigma = (
            E
            / (1 + nu)
            * (
                eps
                + np.eye(3)[None, :, :, None]
                * np.einsum("piir->pr", eps)[:, None, None, :]
                * nu
                / (1 - 2 * nu)
            )
        )
        ref = loads.stress(X)
        err = abs(sigma - ref).max(axis=(0, 1, 2)) / np.maximum(
            1, abs(ref).max(axis=(0, 1, 2))
        )
        if not (err < 1e-8).all():
            raise AssertionError((key, err, sol.residual))
        errors.append(err)
        return X, u, g, sigma

    for cell in m.frames:
        read(cell[0], quadrature(m, cell, 4)[0])
        if m.maps[cell[0]][-1] != 1:
            pts = np.ones((9, 3))
            pts[:, 0] = np.linspace(0, 1, len(pts))
            if not abs(read(cell[0], pts)[-1][:, :, :, 2]).max() > 1e-8:
                raise AssertionError("inactive rail")
    traces(m, read)
    return sol, np.max(errors, axis=0)


def traces(m, read):
    from test_star import trace_checks
    from itertools import product

    trace_checks(m.inner, read)
    grid = np.array(list(product(np.linspace(0, 1, 5), repeat=2)))
    keys = {v: k for k, v in m.inner.ids.items()}
    for a, b, o in m.ring.pairs:
        u = grid.copy()
        for axis, key in enumerate(("flip_first", "flip_second")):
            if o.get(key):
                u[:, axis] = 1 - u[:, axis]
        if o.get("swap"):
            u = u[:, ::-1]
        sides = [
            read(keys.get(i, i), np.insert(points, d, h, axis=1))
            for (i, d, h), points in [(a, grid), (b, u)]
        ]
        for left, right in zip(*sides, strict=True):
            np.testing.assert_allclose(left, right, atol=1e-8, rtol=1e-8)


def check_space(m):
    # Common physical monomials must really be present on ALL cells.
    from chain import powers
    from chart import y, z
    from exterior import outgoing
    from star_geometry import controls

    common = {
        next(iter(col.values())) for col in m.columns if len(set(col.values())) == 1
    }
    assert common == {x**i * y**j * z**k for i, j, k in powers(4)}
    A = outgoing(m.ring, m.columns)
    assert A.rank() == 38 and {j for _, j in A.to_dok()} == set(range(38))
    # Independent positive-part formula for the blocked column. Bound
    # signs on each exterior chart using actual homogeneous controls.
    for i, (X, Y, Z, W) in m.ring.maps.items():
        factors = (X - m.inner.alpha * Y, W - Y, Z)
        if any(max(controls(p)) <= 0 for p in factors):
            expected = x.ring.zero
        else:
            assert all(min(controls(p)) >= 0 for p in factors)
            expected = ((x - m.inner.alpha * y) * (1 - y) * z) ** 2
        assert m.columns[37][i] == expected
    assert sum(bool(m.columns[37][i]) for i in m.ring.maps) == 4


def instance(seed):
    from generate_ring import generate
    from ring_elastic import Patch
    from test_turn import moved

    body, cells, ends = generate(seed)
    m = Patch(body, cells, 8, end_faces=ends, extended=False)
    t = Patch(moved(body), cells, 8, end_faces=ends, extended=False)
    check_space(m)
    assert m.maps == t.maps and m.columns == t.columns
    a, _ = patch(m, 7, 0.3, 16)
    b, _ = patch(t, 7, 0.3, 16)
    np.testing.assert_allclose(b.work, a.work * [8, 8, 2], atol=0, rtol=1e-8)


class Exterior(unittest.TestCase):
    def test_seeded(self):
        from multiprocessing import get_context

        with get_context("spawn").Pool(5) as pool:
            pool.map(instance, range(12, 62), chunksize=1)

    def test_extensions(self):
        from exterior import extend, audit_lift, complete, outgoing
        from chart import y, z
        from generate_ring import generate
        from ring_elastic import Patch

        b, c, e = generate(12)
        m = Patch(b, c, 8, end_faces=e, extended=False)
        cols = m.inner.columns
        r = m.ring
        for d in (4, 5):
            s = extend(r, cols, d)
            self.assertEqual(set(range(len(cols))) - s.allowed.keys(), {37})
            # Independent obstruction: trace of g²z²(1-y)² on x=1
            # contains y^4 z² with nonzero coefficient.
            self.assertEqual(
                cols[37]["core", 1, 0].compose(x, 1)[0, 4, 2], m.inner.alpha**2
            )
        with self.assertRaisesRegex(ValueError, "incompatible"):
            complete(r, cols, {}, False)
        result = extend(r, cols, 6, closed=True)
        self.assertEqual(set(result.allowed), set(range(38, 42)))
        self.assertEqual(len(extend(r, cols, 6).allowed), len(cols))
        A = outgoing(r, m.columns)
        self.assertEqual(A.rank(), 38)
        self.assertTrue(all(j < 38 for _, j in A.to_dok()))
        # A trace-preserving perturbation with a normal derivative defect.
        i, _, f = r.attachments[0]
        bad = m.columns[-1].copy()
        bad[i] += f
        with self.assertRaisesRegex(ValueError, "star jet"):
            audit_lift(r, m.columns[-1], bad)
        with self.assertRaisesRegex(ValueError, "end jet"):
            audit_lift(r, m.columns[0], m.columns[0], True)
        # Actual compact columns are independent even on just the star:
        # their top four axial powers multiply y²z² on the core, not foot.
        for k, col in enumerate(m.columns[-4:]):
            self.assertEqual(col["core", 0, 0], x**k * y**2 * z**2)
            self.assertFalse(col["foot", 0, 0])

    def test_refusals(self):
        from copy import deepcopy
        from generate_ring import generate
        from ring_elastic import Patch
        from test_star import generated

        with self.assertRaisesRegex(ValueError, "incomplete exterior"):
            Patch(*generated(12), 8)
        original = generate(12)
        for case in ("cut", "position", "orientation", "rail"):
            b, c, e = deepcopy(original)
            if case == "cut":
                e.append(e[0])
            if case == "position":
                outer = b["parents"][-1]
                outer["controls"][0][0] += 1
            if case == "orientation":
                link = next(
                    a
                    for a in b["interfaces"]
                    if a["first"]["parent"] == c[-1]["native_parent_id"]
                    or a["second"]["parent"] == c[-1]["native_parent_id"]
                )
                link["orientation"]["flip_first"] = True
            if case == "rail":
                next(v for v in reversed(c) if v["rails"])["rails"] = []
            snapshot = deepcopy((b, c, e))
            with self.subTest(case=case), self.assertRaises(ValueError):
                Patch(b, c, 8, end_faces=e)
            self.assertEqual(snapshot, (b, c, e))


if __name__ == "__main__":
    unittest.main()
