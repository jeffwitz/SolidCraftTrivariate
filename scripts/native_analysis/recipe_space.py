"""Straight sweep fields: matching rational sections and cubic C1 runs."""

from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.interpolate import BSpline


class OutsideRecipe(ValueError):
    """An unsupported history or class, before assembly only."""


def columns(certifier, raw, budget):
    result = subprocess.run(
        [certifier, "--recipe", str(budget)], input=raw, capture_output=True
    )
    if result.returncode == 3 and not result.stdout:
        raise OutsideRecipe(result.stderr.decode().strip())
    if result.returncode or not result.stdout:
        raise ValueError(result.stderr.decode() or "empty recipe certificate")
    return list(map(json.loads, result.stdout.splitlines()))


def axial(j, layers, floor):
    """Rows are cubic Bernstein coefficients. Same chart and physical step."""
    t = np.eye(4)
    if j and j != floor:
        t[0, :2] = 0.5
    if j + 1 < layers and j + 1 != floor:
        t[3, 2:] = 0.5
    return t


def topology(rows, n):
    # Match the entire original *homogeneous* vertical side, never just its
    # ends, centroid or a physical coefficient position. z runs fastest.
    edges = defaultdict(list)
    previous = {}
    ids = np.arange(len(rows) * n * n * 4).reshape(-1, n, n, 4)
    rep = np.arange(ids.size)

    def root(i):
        while i != rep[i]:
            rep[i] = rep[rep[i]]
            i = rep[i]
        return i

    def join(a, b):
        for i, j in zip(a.flat, b.flat, strict=True):
            rep[root(i)] = root(j)

    smooth = rough = 0
    for r, grid in zip(rows, ids, strict=True):
        net = np.array(r["controls"], object).reshape(*(d + 1 for d in r["degree"]), 4)
        c, j = r["column"], r["layer"]
        if j:
            index, top, g = previous[c]
            if index != j - 1 or not np.array_equal(top, net[:, :, 0]):
                raise ValueError("broken axial trace")
            if j == r["floor"]:
                join(g[:, :, -1], grid[:, :, 0])
                rough += 1
            else:
                join(g[:, :, -2:], grid[:, :, :2])
                smooth += 1
        elif c in previous:
            raise ValueError("duplicate column")
        previous[c] = j, net[:, :, -1], grid
        for k, s in np.ndindex(2, 2):
            if k == 0 and r["wall"] and r["wall"]["side"] == s:
                continue
            v = np.take(net, -s, k)
            g = np.take(grid, -s, k)
            key = tuple(v.flat)
            rev = tuple(v[::-1].flat)
            edges[min(key, rev)].append(g if key < rev else g[::-1])
    for faces in edges.values():
        if len(faces) != 2:
            raise ValueError("unpaired or nonmanifold interior trace")
        join(*faces)
        rough += 1
    _, inv = np.unique([root(i) for i in range(len(rep))], return_inverse=True)
    return inv.reshape(ids.shape), smooth, rough


def elevated_net(net, p):
    # Exact shared degree elevation, no change to physical coordinates. The
    # geometry is already certified; floats enter only after elevation.
    from gmpy2 import mpq

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    try:
        from src.exact.bernstein import tensor_degree
    finally:
        sys.path.pop(0)
    a = np.vectorize(mpq, otypes=[object])(net)
    for axis in range(a.ndim - 1):
        a = tensor_degree(a, axis, p)
    return a


def elevation(net, p):
    return np.asarray(elevated_net(net, p), float)


class Space:
    def __init__(self, rows):
        self.rows = rows
        self.p = max(
            5 if rows[0]["opening"] else 4, max(max(r["degree"]) for r in rows)
        )
        self.degree = [self.p, self.p, 3]
        if self.p > 6 or len(rows) * (self.p + 1) ** 2 > 7000:
            raise OutsideRecipe("section degree or block storage budget")
        self.ids, self.smooth, self.rough = topology(rows, self.p + 1)
        self.size = int(self.ids.max()) + 1
        self.transforms = []
        self.charts = {}
        self.spans = []
        stations = {}
        for r in rows:
            # The compiler may put two different uniform runs on opposite
            # sides of a C0 floor. Never use a mean step for physical gradients.
            a, _, b = r["controls"][:3]
            z = Fraction(a[2]) / Fraction(a[3])
            h = Fraction(b[2]) / Fraction(b[3]) - z
            j = r["layer"]
            if h <= 0 or stations.setdefault(j, (z, h)) != (z, h):
                raise ValueError("inconsistent axial station")
            if not j and z:
                raise ValueError("axial origin")
            if j and j != r["floor"] and stations[j - 1][1] != h:
                raise ValueError("unequal steps on a smooth axial join")
            self.spans.append((float(z), float(h)))
            self.transforms.append(axial(r["layer"], r["layers"], r["floor"]))
            if not r["layer"]:
                raw = np.array(r["controls"], object).reshape(
                    *(d + 1 for d in r["degree"]), 4
                )
                self.charts[r["column"]] = elevation(
                    raw[:, :, 0, :][..., [0, 1, 3]], self.p
                )

    def coefficients(self, u, i):
        a = u[self.ids[i]]
        return np.einsum("ak,ijkc->ijac", self.transforms[i], a)


def basis(p, x):
    b = BSpline([0] * (p + 1) + [1] * (p + 1), np.eye(p + 1), p)
    return b(x), b(x, 1)


def section(chart, uv):
    """Paired sites; rational shapes, physical gradients and planar Jacobian."""
    p = len(chart) - 1
    (a, da), (b, db) = [basis(p, x) for x in uv.T]

    def product(x, y):
        return (x[:, :, None] * y[:, None, :]).reshape(len(x), -1)

    h = chart.reshape(-1, 3)
    w = h[:, 2]
    xy = h[:, :2] / w[:, None]
    value = product(a, b) * w
    weight = value.sum(1, keepdims=True)
    value /= weight
    deriv = np.stack([product(da, b), product(a, db)], axis=2) * w[None, :, None]
    deriv = (deriv - value[:, :, None] * deriv.sum(1, keepdims=True)) / weight[
        :, :, None
    ]
    jac = xy.T @ deriv
    if not np.all(np.linalg.det(jac) > 0):
        raise ArithmeticError("floating Jacobian")
    return value @ xy, value, deriv @ np.linalg.inv(jac), jac


def response(chart, z, h, coeff, pts, mat):
    xy, v, d, _ = section(chart, pts[:, :2])
    b, g = basis(3, pts[:, 2])
    u = coeff.reshape(-1, 4, 3)

    def interp(a, b):
        return np.einsum("pi,pj,ijc->pc", a, b, u, optimize=True)

    grad = np.stack(
        [interp(d[:, :, 0], b), interp(d[:, :, 1], b), interp(v, g / h)], axis=2
    )
    eps = (grad + grad.swapaxes(1, 2)) / 2
    lam, mu = lame(mat)
    stress = 2 * mu * eps + lam * np.trace(eps, axis1=1, axis2=2)[
        :, None, None
    ] * np.eye(3)
    return np.column_stack([xy, z + h * pts[:, 2]]), interp(v, b), eps, stress


def lame(mat):
    e, nu = mat["young_mpa"], mat["poisson"]
    if not (0 < e < np.inf and -1 < nu < 0.5):
        raise ValueError("invalid elastic constants")
    mu = e / (2 * (1 + nu))
    return 2 * mu * nu / (1 - 2 * nu), mu
