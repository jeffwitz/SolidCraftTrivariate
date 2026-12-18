"""Finite mechanics trial: input net and cubic reference maps."""

import csv
import sys
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from math import factorial
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wall_first"))
from field import read

ROOT = Path.home() / "solidcraft-artifacts" / "mixed-sweep"
FEM = ROOT.parent / "peak-check"
OUT = ROOT / "wall-fem"


def check(path, key):
    if sha256(path.read_bytes()).hexdigest() != key:
        raise ValueError(path)


class Model:
    def __init__(self):
        path = ROOT / "turning/wide/fan.data"
        lift = ROOT / "wall-first/rounded/lift.csv"
        check(path, "471878964dd6644511375b975292d99d36575ad811e6ecb228c718941ae41f16")
        check(lift, "dfb7db8c783ea27ae7311e32a04f54db8712ad0cfbe4402987485e4200a79ee6")
        points, cells, self.faces, self.right = read(path)
        n = len(points)
        self.size = n
        pts = np.array([points[i] for i in range(n)], float)
        self.cells = []
        for i in range(len(cells)):
            rows = cells[i]
            ids = np.array(sorted(set().union(*rows)))
            c = np.array([[r.get(j, 0) for j in ids] for r in rows], float)
            self.cells.append((ids, c * pts[ids, 3], c @ pts[ids]))
        with lift.open() as f:
            ijv = [
                (int(i), int(j), float(Fraction(t)))
                for i, j, t in list(csv.reader(f))[1:]
            ]
        free = np.setdiff1d(np.arange(n), [i for i, j, t in ijv])
        self.free = free
        i, j, v = zip(*(ijv + [(k, k, 1.0) for k in free]))
        self.P = sp.coo_matrix((v, (i, j)), shape=(n, n)).tocsr()[:, free]
        x = pts / pts[:, 3, None]
        assert np.max(abs(self.P @ x[free] - x)) < 1e-10
        with (lift.parent / "faces.csv").open() as f:
            self.ledger = list(csv.DictReader(f))
        self.tips = self.extrema()

    def extrema(self):
        # Joining two triangular windows at each projected x-extremum.
        apices = []
        for ids, c, h in self.cells:
            if len(h) == 40:
                apices.append(h[0, :3] / h[0, 3])
        apices = np.array(apices)
        out = []
        for x in np.unique(apices[:, 0]):
            z = apices[apices[:, 0] == x, 2]
            assert np.ptp(z) == 0
            out.append([x, z[0]])
        return out


def basis(x):
    y = 1 - x
    return np.array([y**3, 3 * x * y * y, 3 * x * x * y, x**3]).T, np.array(
        [-3 * y * y, 3 * y * (y - 2 * x), 3 * x * (2 * y - x), 3 * x * x]
    ).T


def shape(u, n):
    x, y, z = u.T
    b, d = basis(z)
    if n == 64:
        h, j = basis(x)
        w, t = basis(y)

        def mul(a, b):
            return (a[:, :, None] * b[:, None, :]).reshape(len(u), 16)

        v, dx, dy = mul(h, w), mul(j, w), mul(h, t)
    else:
        assert n == 40

        def f(a, b, c):
            if min(a, b, c) < 0:
                return np.zeros_like(x)
            r = factorial(a + b + c) / (factorial(a) * factorial(b) * factorial(c))
            return r * (1 - x) ** a * (x - y) ** b * y**c

        r = []
        for i in range(4):
            for k in range(i + 1):
                a, beta = 3 - i, i - k
                r.append(
                    (
                        f(a, beta, k),
                        3 * (f(a, beta - 1, k) - f(a - 1, beta, k)),
                        3 * (f(a, beta, k - 1) - f(a, beta - 1, k)),
                    )
                )
        v, dx, dy = np.array(r).transpose(1, 2, 0)
    return np.stack(
        [
            (m[:, :, None] * t[:, None, :]).reshape(len(z), n)
            for m, t in ((v, b), (dx, b), (dy, b), (v, d))
        ],
        1,
    )


def maps(B, h):
    shift = h[0, :3] / h[0, 3]
    local = h.copy()
    local[:, :3] -= h[:, 3, None] * shift
    m = (B.reshape(-1, len(h)) @ local).reshape(-1, 4, 4)
    w = m[:, 0, 3]
    x = m[:, 0, :3] / w[:, None]
    J = (m[:, 1:, :3] - m[:, 1:, 3, None] * x[:, None, :]) / w[:, None, None]
    return x + shift, J, m[:, :, 3]


def gradient(B, J, w, c):
    v = (B.reshape(-1, len(c)) @ c).reshape(len(J), 4, -1) / w[:, 0, None, None]
    return np.linalg.inv(J) @ (
        v[:, 1:] - w[:, 1:, None] / w[:, 0, None, None] * v[:, 0, None, :]
    )


def grid(*xs):
    return np.stack(np.meshgrid(*xs, indexing="ij"), axis=-1).reshape(-1, len(xs))


def quad(q, dim):
    t, w = np.polynomial.legendre.leggauss(q)
    return grid(*([(t + 1) / 2] * dim)), grid(*([w / 2] * dim)).prod(1)
