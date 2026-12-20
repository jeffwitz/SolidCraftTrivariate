"""Independent numerical vetoes for manufactured hexes relative to the design cubics."""

from math import pi, comb
from functools import lru_cache
import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from annulus import jacobian


def polynomial(values):
    a, b, c, d = values
    return Polynomial([a, 3 * (b - a), 3 * (c - 2 * b + a), d - 3 * c + 3 * b - a])


def loop(curves):
    polynomials = []
    area = length = 0
    for name, p in curves:
        x, y = map(polynomial, p.astype(float).T)
        polynomials.append((x, y))
        u, v = x.deriv(), y.deriv()
        area += (x * v - y * u).integ()(1) / 2
        length += quad(lambda t: np.hypot(u(t), v(t)), 0, 1, epsabs=1e-10)[0]
    return polynomials, abs(area), length


def reference(stock):
    x0, x1, y0, y1, h = map(float, stock.bounds)
    r = float(stock.radius)
    a = x1 - x0 - 2 * r
    b = y1 - y0 - 2 * r
    blank = (
        (a + 2 * r) * (b + 2 * r) * (h - r)
        + a * b * r
        + pi * (a + b) * r * r / 2
        + 8 * r**3 / 3
    )
    p, through, _ = loop(stock.curves[0])
    q, lateral, perim = loop(stock.curves[1])

    def width(t, curves):
        v = [
            y(s.real)
            for x, y in curves
            for s in (x - t).roots()
            if abs(s.imag) < 1e-10 and 0 <= s.real <= 1
        ]
        if not v:
            return 0
        assert len(v) == 2, (t, v)
        return abs(v[1] - v[0])

    cuts = sorted(
        {
            x(s.real)
            for x, _ in p + q
            for s in [0, 1, *x.deriv().roots()]
            if abs(s.imag) < 1e-10 and 0 <= s.real <= 1
        }
    )
    overlap = 0
    for u, v in zip(cuts, cuts[1:]):
        overlap += quad(
            lambda t: width(t, p) * width(t, q), u, v, epsabs=2e-8, epsrel=1e-10
        )[0]
    d = float(stock.depth)
    bevel = perim * d * d / 2 + pi * d**3 / 3
    before = blank - h * through - (float(stock.floor) - y0) * lateral + overlap
    return dict(
        blank=blank,
        through_area=through,
        floor=lateral,
        overlap=overlap,
        before=before,
        after=before - bevel,
        wedge=bevel,
    )


@lru_cache(None)
def rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def mat(n, p):
    return np.stack(
        [comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(n + 1)], axis=1
    )


def measure(net, proof):
    h = net.astype(float)
    j = jacobian(h, np.linspace(0, 1, 3))
    d = np.linalg.det(j)
    k = np.linalg.cond(j)
    assert d.min() >= float(proof[0]) * (1 - 1e-8) > 0 and k.max() ** 2 <= float(
        proof[1]
    ) * (1 + 1e-8)
    sc = d / np.prod(np.linalg.norm(j, axis=-2), axis=-1)
    # det has tensor degrees at most 3p_i−1. For rational rim use
    # higher integration order; exactness is not claimed on those cells.
    rational = not np.all(h[..., 3] == 1)
    rules = [rule(16 if rational else (3 * (n - 1) + 1) // 2) for n in h.shape[:3]]

    def evaluate(c):
        return np.einsum(
            "pi,qj,rk,ijkd->pqrd",
            *(mat(n - 1, x) for n, (x, w) in zip(c.shape, rules)),
            c,
            optimize=True,
        )

    if rational:
        ph = evaluate(h)
        w = ph[..., 3:]

    def jac(c):
        if not rational:
            return evaluate(c[..., :3])
        dh = evaluate(c)
        return (dh[..., :3] - ph[..., :3] * dh[..., 3:] / w) / w

    slopes = [jac((n - 1) * np.diff(h, axis=i)) for i, n in enumerate(h.shape[:3])]
    volume = np.einsum(
        "ijk,i,j,k", np.linalg.det(np.stack(slopes, axis=-1)), *(w for x, w in rules)
    )
    return float(volume), float(k.max()), float(sc.min())


def area(f):
    h = f.astype(float)
    assert np.all(h[..., 3] == 1)
    rules = [rule(n) for n in h.shape[:2]]

    def ev(c):
        return np.einsum(
            "pi,qj,ijd->pqd",
            *(mat(n - 1, x) for n, (x, w) in zip(c.shape, rules)),
            c[..., [0, 2]],
        )

    slopes = [ev((n - 1) * np.diff(h, axis=i)) for i, n in enumerate(h.shape[:2])]
    return abs(
        float(
            np.einsum(
                "ij,i,j",
                np.linalg.det(np.stack(slopes, axis=-1)),
                *(w for x, w in rules),
            )
        )
    )
