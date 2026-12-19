"""Independent exterior elasticity solution for an ellipse under unit y stress."""

import numpy as np


def solution(z, a, young, nu):
    # Invert the Joukowski map by selecting its exterior root. No chart
    # parameters, FE strains or differentiation routines from the solver.
    c = (a + 1) / 2
    m = (a - 1) / (a + 1)
    w = np.asarray(z, complex) / (2 * c)
    root = np.sqrt(w**2 - m)
    t = np.where(abs(w + root) >= abs(w - root), w + root, w - root)
    if np.min(abs(t)) < 1 - 1e-10:
        raise ValueError("inside ellipse")
    A, B = c / 4, -c * (2 + m) / 4
    phi = A * t + B / t
    dz = c * (1 - m / t**2)
    p = (A - B / t**2) / dz
    dp = 2 * (B - c * m * p) / t**3 / dz
    # Reflection on the unit circle: phi + z conj(phi') + conj(psi) = 0.
    psi = -A / t - B * t - c * (1 / t + m * t) * p
    dpsi = A / t**2 - B - c * (m - 1 / t**2) * p - c * (1 / t + m * t) * dp
    u = ((3 - nu) / (1 + nu) * phi - z * p.conj() - psi.conj()) * (1 + nu) / young
    dev = (np.conj(z) * dp + dpsi) / dz
    return np.stack((u.real, u.imag), -1), np.stack(
        (2 * p.real - dev.real, 2 * p.real + dev.real, dev.imag), -1
    )


def check(a, young, nu):
    t = np.arange(512) * 2 * np.pi / 512
    z = a * np.cos(t) + 1j * np.sin(t)
    _, s = solution(z, a, young, nu)
    nx, ny = np.cos(t) / a, np.sin(t)
    np.testing.assert_allclose(s[:, 0] * nx + s[:, 2] * ny, 0, atol=1e-11)
    np.testing.assert_allclose(s[:, 2] * nx + s[:, 1] * ny, 0, atol=1e-11)
    np.testing.assert_allclose(s[::256, 1], 1 + 2 * a, atol=1e-11, rtol=0)
    _, far = solution(np.array([1e9 * (1 + 1j)]), a, young, nu)
    np.testing.assert_allclose(far, [[0, 1, 0]], atol=1e-12, rtol=0)
    # Differentiate displacements in Cartesian coordinates at exterior points.
    z *= 1.15
    _, s = solution(z, a, young, nu)
    h = 1e-5
    dx, dy = [
        (solution(z + d * h, a, young, nu)[0] - solution(z - d * h, a, young, nu)[0])
        * young
        / (2 * h)
        for d in (1, 1j)
    ]
    xx, yy, xy = s.T
    np.testing.assert_allclose(
        [dx[:, 0], dy[:, 1], dx[:, 1] + dy[:, 0]],
        [xx - nu * yy, yy - nu * xx, 2 * (1 + nu) * xy],
        atol=1e-7,
        rtol=0,
    )
