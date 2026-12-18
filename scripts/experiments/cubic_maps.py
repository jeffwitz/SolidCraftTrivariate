"""Reference maps shared by cubic tensor and triangular prism experiments."""

from math import factorial
import numpy as np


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


def grid(*xs):
    return np.stack(np.meshgrid(*xs, indexing="ij"), axis=-1).reshape(-1, len(xs))
