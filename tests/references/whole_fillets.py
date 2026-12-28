"""Cross-check two analytic stocks. Use normal offsets and solve the
six Cartesian equations independently of the ten-variable certificate.
Each probe is at a fixed original station, including both end surfaces.
"""
import sys

import numpy as np
from rolling_saddles import dome_offsets, offsets, native_halves


def oracle(u, z, domes):
    def equations(x):
        alpha, v, s, t, a, b = x.T
        ca, cb, pa, pb = (dome_offsets if domes else offsets)(alpha, x[:, 1:4])
        da, db = pa - ca, pb - cb
        mid = (da + db) / 2
        w = np.sqrt((mid * mid).sum(axis=1, keepdims=True)) / 2
        h = 1 - z
        p = ca + (h*h*da + 2*h*z*mid/w + z*z*db) / (h*h + 2*h*z*w + z*z)
        if domes:
            g = u * (1 - u)
            xyz = [40*u, 36*a + 2*g + 2*b*(1-b), 32*b + 4*g + 2*a*(1-a)]
        else:
            xyz = [42*u + 5*a*b, 36*a + 4*b*u, 30*b + 6*u*a]
        return np.hstack((ca - cb, p - np.stack(xyz, axis=1))), p

    x = np.column_stack((u, np.full_like(u, 2/36), u, np.full_like(u, 2/30),
                         2*(1-z)/36, 2*z/30))
    for _ in range(6):
        f, _ = equations(x)
        j = np.stack([equations(x + 1e-20j * e)[0].imag / 1e-20 for e in np.eye(6)], axis=2)
        x -= np.linalg.solve(j, f[..., None])[..., 0]
    f, p = equations(x)
    assert np.abs(f).max() < 1e-11
    return p, x[:, [0, 2]]


if __name__ == "__main__":
    u, z = np.linspace(0, 1, 257), np.linspace(0, 1, 129)
    exact, stations = oracle(np.repeat(u, len(z)), np.tile(z, len(u))[:, None],
                             "--domes" in sys.argv)
    exact = exact.reshape(len(u), len(z), 3)
    h = native_halves(sys.argv[1], u, z, exact)
    err = np.linalg.norm(h[..., :3] / h[..., 3:] - exact, axis=2)
    print("contact station range", stations.min(), stations.max())
    print("probes", err.size, "max_mm", err.max(), "max_ends_mm", err[[0, -1]].max(),
          "max_rails_mm", err[:, [0, -1]].max())
    assert err.max() < float(sys.argv[2])
