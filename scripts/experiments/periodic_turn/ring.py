"""Periodic rational collar and dyadic cardinal THB with a wrapped direction."""

import numpy as np
from scipy import sparse as sp
from scipy.ndimage import minimum_filter
from physical_thb_space import interpolation
from wall_space import cardinal

N, M = 32, 6


def chart(a, u, v):
    # u runs CCW in turns, v increases from the hole into the solid.
    k = np.floor(4 * u).astype(int)
    x = 4 * u - k
    s = (6 * x + 5 * x**3 - 6 * x**4 + 3 * x**5) / 8
    ds = (6 + 15 * x**2 - 24 * x**3 + 15 * x**4) / 8
    ray = (1j) ** k * (1 + 1j * s) / (1 - 1j * s)
    t = (1 + v) * ray
    d = ((a + 1) - (a - 1) / t**2) / 2
    z = ((a + 1) * t + (a - 1) / t) / 2
    return z, 8j * t * d * ds / (1 + s * s), d * ray


def masks(a, blocked):
    area = np.ones((N, M), bool)
    yield area
    for level in range(4):
        n, m = area.shape
        mid = (np.arange(n) + 0.5) / n
        keep = np.ones(n, bool)
        if level >= 2:
            z, du, _ = chart(a, mid, 0)
            curvature = a / np.hypot(z.real / a, a * z.imag) ** 3
            hit = curvature * abs(du) / n > 0.12
            keep = hit | np.roll(hit, 1) | np.roll(hit, -1)
        if blocked:
            keep &= abs((mid + 0.25) % 0.5 - 0.25) >= 1 / N
        selected = area & keep[:, None] & (np.arange(m) < 3)
        if not selected.any():
            break
        area = selected.repeat(2, 0).repeat(2, 1)
        yield area


def rows(area):
    # Node i uses cells i-2..i. Ignore the exterior of the radial interval.
    return minimum_filter(
        np.pad(area, ((0, 0), (1, 1)), constant_values=True),
        3,
        mode=("wrap", "constant"),
        cval=1,
    )[(np.arange(len(area)) - 1) % len(area)].ravel()


def refine(n, m):
    fold = sp.eye(n, format="csr")[np.arange(n + 2) % n]
    return sp.kron(interpolation(n)[: 2 * n] @ fold, interpolation(m), format="csr")


def spaces(a, blocked, quarter_shift=False):
    T = sp.eye(N * (M + 2), format="csr")
    active = [(0, i) for i in range(T.shape[0])]
    levels = list(masks(a, blocked))
    if quarter_shift:
        levels = [np.roll(mask, len(mask) // 4, axis=0) for mask in levels]
    yield levels[:1], T, active, None
    for level, area in enumerate(levels[1:], 1):
        old = levels[level - 1]
        # True truncation: remove all child contributions with support in area.
        inside = rows(area)
        new = np.flatnonzero(inside)
        R = refine(*old.shape) @ T
        outside = ~rows(area[::2, ::2])
        keep = [i for i, (lev, j) in enumerate(active) if lev < level - 1 or outside[j]]
        parent = R[:, keep].multiply((~inside)[:, None]).tocsr()
        parent.eliminate_zeros()
        fresh = sp.csr_matrix(
            (np.ones(len(new)), (new, np.arange(len(new)))),
            shape=(len(inside), len(new)),
        )
        T = sp.hstack([parent, fresh], format="csr")
        P = sp.vstack([sp.eye(len(active), format="csr")[keep], R[new]], format="csr")
        active = [active[i] for i in keep] + [(level, i) for i in new]
        if np.max(abs((T @ P - R).data), initial=0) > 1e-10:
            raise ValueError("non-nested transfer")
        np.testing.assert_allclose(np.asarray(T.sum(axis=1)), 1, rtol=0, atol=1e-12)
        yield levels[: level + 1], T, active, P


def basis(shape, T, u, v, left=False):
    # Use the shared cardinal evaluator in cell units; wrap angular columns.
    n, m = shape
    ij = np.column_stack((u * n, v * m))
    cells = np.minimum(ij.astype(int), [n - 1, m - 1])
    if left:
        cells[:, 0] -= 1
        wrap = cells[:, 0] < 0
        cells[wrap, 0] += n
        ij[wrap, 0] += n
    ids, b = cardinal(m, ij / m, cells)
    b[:, 1] *= n / m
    ids %= T.shape[0]
    return [
        sp.csr_matrix(
            (row.ravel(), ids.ravel(), np.arange(0, 9 * len(u) + 1, 9)),
            shape=(len(u), T.shape[0]),
        )
        @ T
        for row in b.transpose(1, 0, 2)
    ]
