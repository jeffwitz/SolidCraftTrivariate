"""Independent normal-derivative correction using complex-step differentiation."""

import numpy as np


def residual(net, rail, data, x):
    (a, ha), (b, hb) = rail
    t = x[:, 3 - a - b]
    n = net.transpose(3 - a - b, a, b, 3)[:, :: 1 - 2 * ha, :: 1 - 2 * hb]
    p = np.polynomial.polynomial.polyval(t, data[:4])
    q = data[4] + data[5] * t

    def lag(t):
        return np.stack(
            [(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)], axis=-1
        )

    def evaluate(t, a, b):
        base = lag(b) * np.array([2, 1.25, 1])
        return np.einsum("ni,j,k,ijkd->nd", lag(t), lag(a), base / base.sum(), n)

    # Derivatives of each quadratic numerator on the rail.
    origin = evaluate(t, 0, 0)
    da = 4 * (evaluate(t, 0.5, 0) - origin) - (evaluate(t, 1, 0) - origin)
    db = 2.5 * (evaluate(t, 0, 0.5) - origin) - 0.5 * (evaluate(t, 0, 1) - origin)
    dt = np.stack([4 * t - 3, 4 - 8 * t, 4 * t - 1], axis=1) @ n[:, 0, 0]
    return da / p[:, None] + q[:, None] * dt - db


def delta(cell, data, x):
    net = np.asarray(cell["u_mm"]).reshape(3, 3, 3, -1)
    rails = cell["rails"]
    b, hb = rails[0][1]
    v = 1 - x[:, b] if hb else x[:, b]
    weights = []
    total = 0
    for i, rail in enumerate(rails):
        a, ha = rail[0]
        w = (x[:, a] if ha else 1 - x[:, a])[:, None] ** 2
        total = total + w * residual(net, rail, data[6 * i : 6 * i + 6], x)
        weights.append(w)
    if len(rails) == 2:
        corner = x.copy()
        for (a, ha), _ in rails:
            corner[:, a] = int(ha)
        total -= weights[0] * weights[1] * residual(net, rails[1], data[6:], corner)
    return (v * (1 - 2 * v) * (1 - v) ** 2)[:, None] * total


def correction(cell, data, x):
    if len(data) != 6 * len(cell["rails"]):
        raise ValueError("missing rail coefficients")
    derivative = np.stack(
        [delta(cell, data, x + 1j * 1e-25 * axis).imag / 1e-25 for axis in np.eye(3)],
        axis=-1,
    )
    return delta(cell, data, x), derivative
