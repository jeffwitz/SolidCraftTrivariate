"""Numerical control S. No production map, lookup or moment routines."""

from itertools import product
from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import roots_legendre


@lru_cache(maxsize=1)
def gauss():
    x, w = roots_legendre(5)
    return (x + 1) / 2, w / 2


def factors(edges, cut, degree):
    # Interpolate equispaced homogeneous samples with products of linear factors.
    a = np.empty(2 * len(edges) - 1)
    a[::2] = edges
    a[1::2] = edges[:-1] + cut * np.diff(edges)
    x, w = gauss()
    t = (a[:-1, None] + np.diff(a)[:, None] * x).ravel()
    weight = (np.diff(a)[:, None] * w).ravel()
    sites = np.linspace(0, 1, degree + 1)
    v = np.ones((len(t), len(sites)))
    d = np.zeros_like(v)
    for i, p in enumerate(sites):
        for j, r in enumerate(sites):
            if i != j:
                d[:, i] = (d[:, i] * (t - r) + v[:, i]) / (p - r)
                v[:, i] *= (t - r) / (p - r)
    return [
        (v[s : s + 40], d[s : s + 40], weight[s : s + 40]) for s in range(0, len(t), 40)
    ]


def points(net, block):
    def contract(derivative):
        a = net
        for axis, pair in enumerate(block):
            a = np.tensordot(a, pair[int(axis == derivative)], axes=(0, 1))
        return a.reshape(4, -1)

    hom = contract(-1)
    if not np.all(hom[3] > 0):
        raise ValueError("nonpositive denominator")
    x = hom[:3] / hom[3]

    def tangent(axis):
        a = contract(axis)
        return (a[:3] - x * a[3]) / hom[3]

    u, v, w = map(tangent, range(3))
    det = np.einsum("ij,ij->j", u, np.cross(v, w, axis=0))
    if not np.all(det > 0):
        raise ValueError("nonpositive interior determinant")
    weights = np.einsum("i,j,k->ijk", *(b[2] for b in block)).ravel()
    return x, weights * det


def reduction(x, weights, shape, owner, base, scale, result):
    if not (np.all(x >= -1.0e-10) and np.all(x <= shape[:, None] + 1.0e-10)):
        raise ValueError("chart outside frame")
    ijk = np.floor(x * scale[-1, :, None]).astype(np.int64)
    ids = owner[tuple(np.clip(ijk, 0, np.array(owner.shape)[:, None] - 1))]
    t = x * scale[ids].T - base[ids].T
    if not (np.all(t >= -1.0e-9) and np.all(t <= 1 + 1.0e-9)):
        raise ValueError("inconsistent leaf ownership")
    # Sum separable products over samples grouped by leaf.
    rows, inv = np.unique(ids, return_inverse=True)
    powers = [np.polynomial.polynomial.polyvander(a, 4) for a in t]
    a, b, c = powers
    order = np.argsort(inv, kind="stable")
    # Group contributions in leaf-major order, with powers nested inside.
    mat = csr_matrix(
        (weights[order], order, np.cumsum(np.r_[0, np.bincount(inv)])),
        shape=(len(rows), len(weights)),
    )
    yz = (b[:, :, None] * c[:, None, :]).reshape(-1, 25)
    for i in range(5):
        result[rows, 25 * i : 25 * (i + 1)] += mat @ (a[:, i, None] * yz)


def integrate(cells, frame, layout, partitions):
    shape = np.asarray(frame["n"])
    rows = np.vstack(layout["rows"])
    scales = np.repeat(layout["scales"], [len(r) for r in layout["rows"]], axis=0)
    # Construct the inverse table by filling disjoint index boxes from
    # physical bounds, independently of the production lookup.
    owner = np.full(shape * layout["scales"][-1], -1, np.int32)
    jumps = layout["scales"][-1] // scales
    for i, (start, width) in enumerate(zip(rows * jumps, jumps, strict=True)):
        owner[tuple(map(slice, start, start + width))] = i
    if np.any(owner < 0):
        raise ValueError("uncovered leaves")
    out = np.zeros((len(rows), 125))
    count = 0
    for cell, panels in zip(cells, partitions, strict=True):
        deg = np.array(cell["field_degrees"])
        xyz = np.asarray(cell["field_xyz"])
        weights = np.asarray(cell["field_weights"])
        net = (np.c_[xyz - xyz[0], np.ones(len(xyz))] * weights[:, None]).reshape(
            *(deg + 1), 4
        )
        rules = [
            factors(edges, cut, d)
            for edges, cut, d in zip(panels, (0.43, 0.57, 0.43), deg, strict=True)
        ]
        for block in product(*rules):
            pos, w = points(net, block)
            grid = frame["axes"].T @ (pos + (xyz[0] - frame["origin"])[:, None])
            reduction(grid / frame["h"][:, None], w, shape, owner, rows, scales, out)
            count += len(w)
    return np.split(out, layout["offsets"][1:-1]), count


def check():
    # An affine box with a T-junction, then an invertible quadratic map
    # of the same volume. All 125 exact local moments are known.
    axes = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    frame = dict(
        n=np.array([2, 1, 1]),
        origin=np.array([7, -3, 5]),
        h=np.array([2, 3, 4]),
        axes=axes,
    )
    fine = np.array(list(product([2, 3], [0, 1], [0, 1])))
    layout = dict(
        rows=[np.zeros((1, 3), int), fine],
        scales=np.array([[1] * 3, [2] * 3]),
        offsets=[0, 1, 9],
    )
    ref = 1 / np.prod(np.array(list(product(range(1, 6), repeat=3))), axis=1)
    for nonlinear in (False, True):
        cells = []
        for lo, step in zip(np.vstack(layout["rows"]), [1.0] + [0.5] * 8):
            x = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
            if nonlinear:
                x += 0.2 * x * (1 - x)
            world = ((x + lo) * step * frame["h"]) @ axes.T + frame["origin"]
            cells.append(
                dict(field_degrees=[2] * 3, field_weights=[1] * 27, field_xyz=world)
            )
        values, count = integrate(cells, frame, layout, [[[0.0, 1.0]] * 3] * 9)
        assert count == 9000
        target = np.array([24.0] + [3.0] * 8)[:, None] * ref
        np.testing.assert_allclose(np.vstack(values), target, atol=1e-12, rtol=1e-12)


if __name__ == "__main__":
    check()
