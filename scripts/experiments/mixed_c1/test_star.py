"""Independent loads on the exact collar/turn/bottom union."""

import unittest

import numpy as np

from elastic import quadrature
from star import Star, contacts
from test_turn import moved, Transmitted


class StarLoads(Transmitted):
    # u = d A(x)^2 [ y^2 (1-y)_+^2 + y^2 (z_+)^2 ]
    # Piecewise-quadratic hinges cross different old attachment faces.
    def derivatives(self, X):
        u, v, w = ((X - self.o) @ self.B).T
        A = (u - self.left) * (1 - u)
        dA = 1 + self.left - 2 * u
        a = A * A
        da = 2 * A * dA
        dda = 2 * dA * dA - 4 * A
        t = np.maximum(1 - v, 0)
        r = np.maximum(w, 0)
        b = v * v * (t * t + r * r)
        db = 2 * v * (t * t + r * r) - 2 * v * v * t
        ddb = 2 * (t * t + r * r) - 8 * v * t + 2 * v * v * (v < 1)
        c = 2 * v * v * r
        grad = np.stack([da * b, a * db, a * c], axis=-1)
        H = np.array(
            [
                [dda * b, da * db, da * c],
                [da * db, a * ddb, 4 * a * v * r],
                [da * c, 4 * a * v * r, 2 * a * v * v * (w > 0)],
            ]
        )
        return grad @ self.B.T, self.B @ H.transpose(2, 0, 1) @ self.B.T


def check_energy(mesh, E, energy):
    # Slice the ORIGINAL footprint analytically in the vertical direction.
    # For the collar integrate its outside curve only (Green's theorem).
    from scipy.integrate import quad
    from scipy.interpolate import BPoly
    from chart import y, z, x
    from numpy.polynomial import Polynomial

    def series(p, axis):
        return Polynomial(
            [
                float(p.get(tuple(i if j == axis else 0 for j in range(3)), 0))
                for i in range(p.degree((x, y, z)[axis]) + 1)
            ]
        )

    curve = BPoly(np.asarray(mesh.turn.curve, float)[:, None, :], [0.0, 1.0])
    depth = [series(-mesh.maps["foot", s, 0][2].compose(y, 0), 0) for s in (0, 1)]
    width = float(mesh.maps["rim", 0, 0][1].get((0, 1, 0)))
    Y, Z, W = [series(f.compose(y, 1), 2) for f in mesh.maps["rim", 0, 1][1:]]

    def outer(w, k):
        dz = (Z.deriv()(w) * W(w) - W.deriv()(w) * Z(w)) / W(w) ** 2
        return (Y(w) / W(w) - 1) * (Z(w) / W(w) - 0.5) ** k * dz

    def slab(u, k):
        return sum(
            ((0.5 + d(u)) ** (k + 1) + 0.5 ** (k + 1))
            / (k + 1)
            * ((1 - curve(u)[1]) * curve(u, 1)[0] if not s else 1)
            for s, d in enumerate(depth)
        )

    scale = np.linalg.det(mesh.frame.astype(float)) / (2 * E)
    for i, k in enumerate((0, 2)):
        core = quad(slab, 0, 1, args=(k,))[0]
        rim = width * 0.5 ** (k + 1) / (k + 1) + quad(outer, 0, 1, args=(k,))[0]
        reference = scale * (core + (1 - curve(0)[0]) * rim)
        np.testing.assert_allclose(energy[i], reference, rtol=1e-8, atol=0)


def check_rank(mesh):
    from star import trace_operator

    rows, T = trace_operator(mesh)
    assert len({(i, f) for i, f, k, m in rows}) == 17
    assert T.rref()[1] == tuple(range(38))
    assert all(i < 38 for _, i in T.to_dok())


def patch(mesh, n, E, nu):
    loads = StarLoads(mesh, mesh.turn, mesh.alpha, E, nu)
    sol = mesh.solve(n, E, nu, loads, residual_limit=1e-8)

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
            raise AssertionError((key, err))
        return X, u, g, sigma

    for cell in mesh.frames:
        read(cell[0], quadrature(mesh, cell, 4)[0])
    for side in range(2):
        pts = np.ones((9, 3))
        pts[:, 0] = np.linspace(0, 1, len(pts))
        if not abs(read(("rim", side, 1), pts)[-1][:, :, :, 2]).max() > 0:
            raise AssertionError("inactive rail")
    check_energy(mesh, E, sol.work)
    trace_checks(mesh, read)
    return sol


def generated(seed):
    from math import lcm
    from random import Random
    from itertools import product
    from test_turn import generated as turn_body
    from turn import candidates
    from chart import R
    from mixed_bernstein import box_coefficients

    rng = Random(seed)
    b = turn_body(rng)
    _, _, t, _ = candidates(b, 8)[0]
    full = [[[0, 1], [1, 1]]] * 2
    cells = []
    open_faces = set()

    def add_cell(k, span=(0, 1), rail=False):
        cells.append(
            dict(
                native_parent_id=k,
                domain=[[0, 1], [0, 1], list(span)],
                rails=[[[1, True], [2, True]]] if rail else [],
            )
        )
        open_faces.update(product([k], range(3), range(2)))

    def face(f):
        k, d, h = f
        open_faces.remove(f)
        return dict(parent=k, axis=d, upper=bool(h), domain=full)

    def join(p, q, rev=False):
        if rng.randrange(2):
            p, q = q, p
        b["interfaces"].append(
            dict(
                first=face(p),
                second=face(q),
                orientation=dict(swap=False, flip_first=False, flip_second=rev),
            )
        )

    def parent(key, P, W=R.one, rail=False):
        xyz = [W * (u * t.triad[k][k] + t.origin[k]) for k, u in enumerate(P)]
        polys = [*xyz, W]
        deg = [max(s) for s in zip(*(p.degrees() for p in polys))]
        pts = list(zip(*(box_coefficients(p, deg) for p in polys)))
        weight = rng.randint(1, 13) * lcm(*(v.denominator for p in pts for v in p))
        b["parents"].append(
            dict(
                id=key,
                degrees=deg,
                shape=[d + 1 for d in deg],
                knots=[[[0, 1]] * (d + 1) + [[1, 1]] * (d + 1) for d in deg],
                controls=[[int(v * weight) for v in p] for p in pts],
            )
        )
        add_cell(key, rail=rail)

    return assemble(b, t, rng, cells, add_cell, face, join, parent, open_faces, full)


def assemble(b, t, rng, cells, add_cell, face, join, parent, open_faces, full):
    from chart import QQ, x, y, z

    h = QQ(rng.randint(4, 12), 8)
    c = QQ(rng.randint(1, 4), 8)
    D = QQ(rng.randint(3, 10), 4)
    bend = QQ(rng.randint(1, 5), 10)
    for s, (X, Y, _) in enumerate(t.maps()):
        add_cell(s, (0, 0.5))
        add_cell(s, (0.5, 1))
        open_faces.remove((s, 0, 1 - s))
        f, r, u = s + 2, s + 4, s + 6
        parent(
            f,
            (
                X,
                Y.compose(y, 1 - z),
                (y - 1) * (D + QQ(rng.randint(1, 4), 8) * (x + s - 1) ** 2),
            ),
        )
        parent(
            r,
            (
                X + bend * (x if not s else 1 - x) * y * (1 - y) * z * (1 - z),
                1 + h * y,
                z / 2,
            ),
        )
        parent(
            u,
            (X, 1 + h * y * (1 - c * z**2), (1 + z + y * y * z * (1 - z)) / 2),
            1 + c * z * z,
            True,
        )
        join((s, 2, 0), (f, 1, 1), True)
        join((r, 2, 1), (u, 2, 0))
        # Two half-height collar attachments on one core parent.
        for k, v in enumerate((r, u)):
            core = dict(
                parent=s, axis=1, upper=True, domain=[full[0], [[k, 2], [k + 1, 2]]]
            )
            b["interfaces"].append(
                dict(
                    first=core,
                    second=face((v, 1, 0)),
                    orientation=dict(swap=False, flip_first=False, flip_second=False),
                )
            )
        open_faces.remove((s, 1, 1))
    for k in (2, 4, 6):
        join((k, 0, 1), (k + 1, 0, 0))
    b["boundary_regions"] = [dict(region=face(f)) for f in sorted(open_faces)]
    rng.shuffle(cells)
    rng.shuffle(b["interfaces"])
    return b, cells


def trace_checks(mesh, read):
    from scipy.interpolate import BPoly
    from scipy.optimize import brentq
    from itertools import product

    curve = BPoly(np.asarray(mesh.turn.curve, float)[:, None, :], [0.0, 1.0])
    grid = np.array(list(product(np.linspace(0, 1, 7), repeat=2)))
    for i, j, _ in contacts(mesh.alpha):
        if i[0] == j[0]:
            axis = 0 if i[1] != j[1] else 2
            p = np.insert(grid, axis, 1, axis=1)
            q = np.insert(grid, axis, 0, axis=1)
        else:
            # Invert the OLD boundary x parametrization independently; do
            # not pair by equal UV after the shift. Cover all three overlaps.
            rim = j[0] == "rim"
            p = np.insert(grid, 1 if rim else 2, int(rim), axis=1)
            X = read(i, p)[0]
            coords = (X - mesh.origin) @ mesh.inverse
            keep = (coords[:, 0] > 0) if j[1] else (coords[:, 0] < 0)
            p = p[keep]
            q = []
            if not len(p):
                raise AssertionError("unvisited overlay")
            for u, v, w in coords[keep]:
                if j[1]:
                    k, h = u, 0
                else:
                    k = brentq(lambda r: curve(r)[0] - max(u, curve(0)[0]), 0, 1)
                    h = curve(k)[1]
                q.append([k, 0, 2 * w - j[2]] if rim else [k, 1, (1 - v) / (1 - h)])
            q = np.array(q)
        for lhs, rhs in zip(read(i, p), read(j, q), strict=True):
            np.testing.assert_allclose(lhs, rhs, atol=1e-8, rtol=1e-8)


def instance(seed):
    body, cells = generated(seed)
    a = Star(body, cells, 8, extended=False)
    b = Star(moved(body), cells, 8, extended=False)
    check_rank(a)
    assert a.maps == b.maps and a.columns == b.columns
    s = patch(a, 16, 7, 0.3)
    t = patch(b, 16, 7, 0.3)
    np.testing.assert_allclose(t.work, s.work * [8, 8, 2], atol=0, rtol=1e-8)


class Stars(unittest.TestCase):
    def test_seeded(self):
        from multiprocessing import get_context

        with get_context("spawn").Pool(4) as pool:
            pool.map(instance, range(1871, 1921), chunksize=1)

    def test_refusals(self):
        from copy import deepcopy

        original = generated(1871)
        for fault in ("missing", "extra", "gauge", "floor", "collar", "flip", "cut"):
            body, cells = deepcopy(original)
            if fault == "missing":
                next(c for c in cells if c["rails"])["rails"] = []
            if fault == "extra":
                next(c for c in cells if not c["rails"])["rails"] = [
                    [[1, True], [2, True]]
                ]
            if fault == "gauge":
                body["parents"][-1]["controls"][0][3] = 0
            if fault == "floor":
                body["parents"][2]["controls"][0][0] += 1
            if fault == "collar":
                body["parents"][3]["controls"][0][0] += 1
            if fault == "flip":
                next(
                    lk for lk in body["interfaces"] if lk["orientation"]["flip_second"]
                )["orientation"]["flip_second"] = False
            if fault == "cut":
                next(c for c in cells if c["rails"])["domain"][2][0] = 0.1
            snapshot = deepcopy((body, cells))
            with self.subTest(fault=fault), self.assertRaises(ValueError):
                Star(body, cells, 8)
            self.assertEqual(snapshot, (body, cells))

    def test_rail_order(self):
        from chart import R, y, z
        from star_geometry import upper_section

        for power in (0, 1, 2):
            Z = (1 + z + y * y * z * (1 - z) * power) / 2
            section = (1 + y, Z, R.one)
            if power != 1:
                with self.assertRaises(ValueError):
                    upper_section(section, R.one)
            else:
                upper_section(section, R.one)

        # Zero first derivative in w at the corner: although the determinant
        # is positive in the interior, this is not a simple rail certificate.
        with self.assertRaises(ValueError):
            upper_section(
                (1 + y, (1 + z + y * (1 - (1 - z) ** 3 - z)) / 2, R.one), R.one
            )

    def test_c0(self):
        from chart import R, y, z
        from star import certify

        m = Star(*generated(1871), 8)
        for region, f in [("foot", z), ("rim", y - 1)]:
            p = {key: f if key[0] == region else R.zero for key in m.maps}
            with self.assertRaisesRegex(ValueError, "incompatible"):
                certify(p, m.alpha)
        with self.assertRaisesRegex(ValueError, "exterior"):
            certify(
                dict.fromkeys(m.maps, R.one),
                m.alpha,
                compact=True,
                left=m.turn.curve[0][0],
            )


if __name__ == "__main__":
    unittest.main()
